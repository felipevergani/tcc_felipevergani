# =============================================================================
# 03_baseline_rf.R  —  Random Forest de referência (ignora a censura)
# Autor: Felipe Brun Vergani (2026)
# TCC: Aprendizado de Máquina na Modelagem de Dados Censurados (estoque de COS)
# -----------------------------------------------------------------------------
# Random Forest de regressão que prevê o estoque cumulativo tratando os perfis
# censurados como se fossem medições exatas. Serve de referência para os
# métodos que tratam a censura (scripts 04 a 06).
# Entradas: data/processed/perfil_sobrevivencia.rds  (já imputado no 02)
#           data/processed/meta_preditores.rds
#           data/processed/ambiente.rds              (N_CORES, do 00_ambiente.R)
# Saídas:   outputs/tabelas/03_baseline_rf.csv          métricas
#           outputs/tabelas/03_baseline_rf_pred.csv     predições fora da dobra de
#                                                       todos os perfis (usadas no 07)
#           outputs/tabelas/03_eficiencia_dobras.csv    tempo, CPU e memória por dobra
#           outputs/tabelas/03_eficiencia.csv           média e desvio-padrão entre dobras
#           outputs/figuras/03_obs_vs_pred_*.png
# -----------------------------------------------------------------------------
# Definições:
#  - Validação cruzada espacial com as dobras do 02 (as mesmas de todos os modelos).
#  - No limite de 30 cm, os perfis sem alvo (nenhuma camada até 30 cm) são
#    descartados (713 perfis).
#  - Dois conjuntos de covariáveis:
#      ampliado = 54 base + 30 SoilGrids + 5 cumulativas do limite L + indicadores de faltante
#      base     = 54 base + indicadores de faltante (sem o bloco SoilGrids)
#  - Alvo em escala bruta (principal) e em escala log (log1p), como sensibilidade
#    à assimetria.
#  - As métricas são calculadas nos perfis completos (evento = 1), em que o
#    estoque real é conhecido.
#  - Hiperparâmetros: 500 árvores e mtry = p/3 (ranger).
#  - Eficiência: cada ajuste roda em um processo separado (callr) para medir o
#    pico de memória; todos os modelos usam N_CORES núcleos.
# =============================================================================

# --- 0. Preparação -----------------------------------------------------------
pacotes <- c("here", "data.table", "ranger", "ggplot2", "callr", "ps")
for (p in pacotes) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
# --- Raiz do projeto ---------------------------------------------------------
# Os caminhos são relativos à raiz do projeto (pasta com TestesProjeto.Rproj):
# data/, R/, scripts/ e outputs/. Quando o script é aberto diretamente no
# RStudio, o diretório de trabalho é levado para a raiz.
if (!file.exists("TestesProjeto.Rproj") && requireNamespace("rstudioapi", quietly = TRUE) &&
    rstudioapi::isAvailable()) {
  .p <- rstudioapi::getSourceEditorContext()$path
  if (nzchar(.p)) setwd(dirname(dirname(normalizePath(.p))))
}
here::i_am("scripts/03_baseline_rf.R")
library(here); library(data.table); library(ranger); library(ggplot2)
source(here("R", "metricas.R"))
source(here("R", "eficiencia.R"))
source(here("R", "tema_figuras.R"))   # padrão visual das figuras

dir_tab <- here("outputs", "tabelas"); dir_fig <- here("outputs", "figuras")
dir.create(dir_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_fig, showWarnings = FALSE, recursive = TRUE)

.linha   <- function(ch = "=", n = 78) cat(strrep(ch, n), "\n", sep = "")
secao    <- function(txt) { cat("\n"); .linha("="); cat("  ", toupper(txt), "\n", sep = ""); .linha("=") }
kv       <- function(k, v) cat(sprintf("  %-40s %s\n", paste0(k, ":"), v))

# --- Configuração -------------------------------------------------------------
set.seed(2026)
LIMITES   <- c(30, 100)
NTREE     <- 500
CONJUNTOS <- c("ampliado", "base")   # conjuntos de covariáveis comparados
ESCALAS   <- c("bruta", "log")       # escala do alvo no ajuste
ISOLAR    <- TRUE                    # TRUE: ajuste em processo separado (mede a memória); FALSE: mesmo processo
amb_rds   <- here("data", "processed", "ambiente.rds")
N_CORES   <- if (file.exists(amb_rds)) readRDS(amb_rds)$N_CORES else
               max(1L, parallel::detectCores() - 1L)

# --- 1. Leitura dos dados ----------------------------------------------------
secao("1. Carregar dados processados")
perfil <- readRDS(here("data", "processed", "perfil_sobrevivencia.rds"))
meta   <- readRDS(here("data", "processed", "meta_preditores.rds"))
stopifnot(!is.null(meta$cumulativas), !is.null(meta$preditores_base))   # confere se o 02_preprocess.R gerou os metadados dos dois conjuntos
flags_todas <- grep("^flag_na_", names(perfil), value = TRUE)

covariaveis <- function(conjunto, L) {
  if (conjunto == "ampliado")
    c(meta$preditores, meta$cumulativas[[as.character(L)]], flags_todas)
  else
    c(meta$preditores_base, setdiff(flags_todas, "flag_na_soilgrids"))
}
kv("Perfis", nrow(perfil)); kv("Dobras (fold)", uniqueN(perfil$fold))
kv("Nucleos usados (N_CORES)", N_CORES)
for (cj in CONJUNTOS) kv(sprintf("Covariaveis '%s' (com flags)", cj), length(covariaveis(cj, 30)))

# --- 2. Funções de ajuste e predição (executadas em processo separado) -------
ajustar_rf <- function(tr, extra) {
  ranger::ranger(x = tr$x, y = tr$y, num.trees = extra$ntree, mtry = extra$mtry,
                 num.threads = extra$nucleos, respect.unordered.factors = "order",
                 seed = 2026)
}
prever_rf <- function(mod, te, extra) {
  predict(mod, te$x, num.threads = extra$nucleos)$predictions
}

# Validação cruzada espacial: treina nas dobras != f e prediz na dobra f
cv_ranger <- function(dados, y, feats, folds, rotulo) {
  pred <- rep(NA_real_, nrow(dados)); efs <- list()
  extra <- list(ntree = NTREE, mtry = max(1L, floor(length(feats) / 3)), nucleos = N_CORES)
  for (f in sort(unique(folds))) {
    tr <- folds != f; te <- folds == f
    r <- rodar_medido(ajustar_rf, prever_rf,
                      tr = list(x = as.data.frame(dados[tr, ..feats]), y = y[tr]),
                      te = list(x = as.data.frame(dados[te, ..feats])),
                      extra = extra, isolar = ISOLAR)
    pred[te] <- r$pred
    efs[[f]] <- cbind(rotulo, fold = f, n_treino = sum(tr), r$eficiencia)
  }
  list(pred = pred, eficiencia = rbindlist(efs))
}

# --- 3. Laço: conjunto × limite × escala ------------------------------------
# 'evento' = estoque de 0-L completo (atingiu L ou contato lítico), como no 04 e no 05.
# 'todos_vs_alvoL' compara com o valor observado em todos os perfis (enviesado pela censura).
resultados <- list(); predicoes <- list(); eficiencia <- list()
t_inicio <- Sys.time()
for (cj in CONJUNTOS) for (L in LIMITES) {
  secao(sprintf("Baseline RF — conjunto '%s', limite %d cm", cj, L))
  alvo_col <- paste0("alvo_", L)
  dat    <- perfil[is.finite(get(alvo_col))]         # descarta perfis sem alvo no limite (caso de 30 cm)
  evento <- as.integer(dat$tempo_espessura >= L | dat$evento_rock == 1)
  feats  <- covariaveis(cj, L)
  y_raw  <- dat[[alvo_col]]
  kv("Perfis usados", nrow(dat)); kv("Covariaveis", length(feats))
  kv("Completos (evento=1)", sprintf("%d (%.1f%%)", sum(evento), 100 * mean(evento)))

  for (esc in ESCALAS) {
    rot <- data.table(modelo = "RF", conjunto = cj, limite = L, escala = esc)
    y_aj <- if (esc == "log") log1p(y_raw) else y_raw
    cv   <- cv_ranger(dat, y_aj, feats, dat$fold, rot)
    pred <- if (esc == "log") expm1(cv$pred) else cv$pred
    eficiencia[[length(eficiencia) + 1]] <- cv$eficiencia

    uc <- evento == 1
    res <- rbind(
      data.table(rot, avaliacao = "completos",      metricas_resumo(y_raw[uc], pred[uc])),
      data.table(rot, avaliacao = "todos_vs_alvoL", metricas_resumo(y_raw, pred)))
    print(res[, .(escala, avaliacao, n, rmse = round(rmse), mae = round(mae),
                  ccc = round(ccc, 3), vies = round(vies))])
    resultados[[length(resultados) + 1]] <- res
    predicoes[[length(predicoes) + 1]] <- data.table(
      rot, id = dat$id, fold = dat$fold, evento = evento, obs = y_raw, pred = pred)

    if (esc == "bruta") {
      g <- fig_obs_pred(y_raw[uc], pred[uc], cor = CORES_MODELO[["RF"]])
      salvar_figura(g, sprintf("03_obs_vs_pred_%dcm_%s.png", L, cj),
                    largura_cm = 8, altura_cm = 8, pasta = dir_fig)
    }
  }
}

# --- 4. Consolidação e gravação ----------------------------------------------
secao("Resultados consolidados (baseline)")
tab <- rbindlist(resultados)
print(tab[avaliacao == "completos", .(conjunto, limite, escala, n, rmse = round(rmse),
                                      mae = round(mae), ccc = round(ccc, 3), vies = round(vies))])
fwrite(tab, file.path(dir_tab, "03_baseline_rf.csv"))
fwrite(rbindlist(predicoes), file.path(dir_tab, "03_baseline_rf_pred.csv"))

secao("Eficiencia computacional (media entre dobras)")
ef_dobras <- rbindlist(eficiencia)
ef <- resumir_eficiencia(copy(ef_dobras), por = c("modelo", "conjunto", "limite", "escala"))
print(ef[, .(conjunto, limite, escala, tempo_ajuste_s, tempo_predicao_s, cpu_ajuste_s,
             razao_cpu, mem_pico_mb, mem_incremento_mb)])
fwrite(ef_dobras, file.path(dir_tab, "03_eficiencia_dobras.csv"))
fwrite(ef, file.path(dir_tab, "03_eficiencia.csv"))
kv("Tempo total do script", sprintf("%.1f min", as.numeric(difftime(Sys.time(), t_inicio, units = "mins"))))
kv("[tabelas salvas]", "03_baseline_rf.csv, 03_baseline_rf_pred.csv, 03_eficiencia*.csv")
