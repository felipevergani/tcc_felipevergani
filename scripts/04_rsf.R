# =============================================================================
# 04_rsf.R  —  Random Survival Forest com o estoque como "tempo"
# Autor: Felipe Brun Vergani (2026)
# TCC: Aprendizado de Máquina na Modelagem de Dados Censurados (estoque de COS)
# -----------------------------------------------------------------------------
# Estrutura de sobrevivência para o estoque de COS até o limite L:
#   tempo  = estoque cumulativo observado até min(profundidade máxima, L)
#   evento = 1 se o estoque de 0-L está completo; 0 se está censurado à direita
# O estoque de 0-L é completo (evento = 1) quando o perfil:
#   (i)  atingiu L, e o estoque de 0-L foi observado inteiro; ou
#   (ii) encontrou a rocha antes de L: abaixo do contato lítico não há COS, então
#        o estoque observado já é o total.
# O perfil é censurado à direita (evento = 0) quando a amostragem termina antes
# de L sem atingir a rocha.
#
# Conversão da curva de sobrevivência em estoque: média restrita (RMST), a
# integral de 0 a H de S(s|x), com o horizonte H igual ao percentil 95 do
# estoque dos perfis completos do treino de cada dobra. Essa forma foi definida
# antes de ver os resultados, por ser o análogo da média da regressão; a
# mediana e o quantil 0,4 da curva são calculados apenas como diagnóstico no
# 04b. Como consequência, a predição nunca ultrapassa H.
#
# Entradas: data/processed/perfil_sobrevivencia.rds, meta_preditores.rds, ambiente.rds
# Saídas:   outputs/tabelas/04_rsf.csv                 métricas
#           outputs/tabelas/04_rsf_pred.csv            predições fora da dobra (todos os perfis)
#           outputs/tabelas/04_eficiencia_dobras.csv   tempo, CPU e memória por dobra
#           outputs/tabelas/04_eficiencia.csv          média e desvio-padrão entre dobras
#           outputs/figuras/04_rsf_obs_vs_pred_*.png
# -----------------------------------------------------------------------------
# Definições (iguais às do 03 sempre que possível, para uma comparação justa):
#  - mesmas dobras espaciais, mesmos dois conjuntos de covariáveis, mesmas
#    métricas (perfis completos) e mesmo número de núcleos;
#  - 500 árvores e mtry = p/3, como no RF; nodesize = 15, padrão do
#    randomForestSRC para sobrevivência, pois cada folha precisa de eventos
#    suficientes para estimar a curva (no RF de regressão o padrão é 5);
#  - regra de divisão log-rank (Ishwaran et al., 2008);
#  - eficiência medida em processo separado (R/eficiencia.R); o tempo de
#    predição inclui a conversão da curva em estoque.
# =============================================================================

# --- 0. Preparação -----------------------------------------------------------
pacotes <- c("here", "data.table", "survival", "randomForestSRC", "ggplot2", "callr", "ps")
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
here::i_am("scripts/04_rsf.R")
library(here); library(data.table); library(ggplot2)
source(here("R", "metricas.R"))
source(here("R", "eficiencia.R"))
source(here("R", "tema_figuras.R"))

dir_tab <- here("outputs", "tabelas"); dir_fig <- here("outputs", "figuras")
dir.create(dir_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_fig, showWarnings = FALSE, recursive = TRUE)
.linha   <- function(ch = "=", n = 78) cat(strrep(ch, n), "\n", sep = "")
secao    <- function(txt) { cat("\n"); .linha("="); cat("  ", toupper(txt), "\n", sep = ""); .linha("=") }
kv       <- function(k, v) cat(sprintf("  %-46s %s\n", paste0(k, ":"), v))
pct      <- function(x) sprintf("%.1f%%", 100 * x)

# --- Configuração -------------------------------------------------------------
set.seed(2026)
LIMITES       <- c(30, 100)
CONJUNTOS     <- c("ampliado", "base")
NTREE         <- 500
NODESIZE      <- 15
SPLITRULE     <- "logrank"
HORIZONTE_PCT <- 0.95        # horizonte H da média restrita: percentil dos estoques completos do treino
ISOLAR        <- TRUE        # TRUE: ajuste em processo separado (mede a memória)
amb_rds <- here("data", "processed", "ambiente.rds")
N_CORES <- if (file.exists(amb_rds)) readRDS(amb_rds)$N_CORES else
             max(1L, parallel::detectCores() - 1L)

# --- 1. Dados ----------------------------------------------------------------
secao("1. Carregar dados")
perfil <- readRDS(here("data", "processed", "perfil_sobrevivencia.rds"))
meta   <- readRDS(here("data", "processed", "meta_preditores.rds"))
stopifnot(!is.null(meta$cumulativas), !is.null(meta$preditores_base))   # confere se o 02_preprocess.R gerou os metadados dos dois conjuntos
flags_todas <- grep("^flag_na_", names(perfil), value = TRUE)
covariaveis <- function(conjunto, L) {          # mesma seleção de covariáveis do 03
  if (conjunto == "ampliado")
    c(meta$preditores, meta$cumulativas[[as.character(L)]], flags_todas)
  else
    c(meta$preditores_base, setdiff(flags_todas, "flag_na_soilgrids"))
}
kv("Perfis", nrow(perfil)); kv("Dobras", uniqueN(perfil$fold)); kv("Nucleos (N_CORES)", N_CORES)

# --- 2. Funções de ajuste e predição (executadas em processo separado) -------
# tr$x e te$x: data.frame com 'tempo', 'evento' e as covariáveis
ajustar_rsf <- function(tr, extra) {
  options(rf.cores = extra$nucleos, mc.cores = 1)
  suppressPackageStartupMessages(library(randomForestSRC))   # o rfsrc procura a função 'Surv' pelo nome
  randomForestSRC::rfsrc(Surv(tempo, evento) ~ ., data = tr$x,
                         ntree = extra$ntree, mtry = extra$mtry, nodesize = extra$nodesize,
                         splitrule = extra$splitrule, importance = "none", seed = -2026)
}
# Predição = média restrita: integral de 0 a H da curva S(s|x), calculada pela
# regra dos retângulos, pois a curva é em escada
prever_rsf <- function(mod, te, extra) {
  options(rf.cores = extra$nucleos, mc.cores = 1)
  suppressPackageStartupMessages(library(randomForestSRC))   # carrega o método predict.rfsrc
  pr <- predict(mod, newdata = te$x[, setdiff(names(te$x), c("tempo", "evento")), drop = FALSE])
  S <- pr$survival; tt <- pr$time.interest; H <- extra$H
  ord <- order(tt); tt <- tt[ord]; S <- S[, ord, drop = FALSE]
  sel <- tt <= H; tt <- tt[sel]; S <- S[, sel, drop = FALSE]
  K <- length(tt); if (K == 0) return(rep(H, nrow(pr$survival)))
  area <- rep(tt[1], nrow(S))                                  # S = 1 antes do primeiro tempo
  if (K >= 2) area <- area + as.numeric(S[, 1:(K - 1), drop = FALSE] %*% diff(tt))
  as.numeric(area + S[, K] * max(0, H - tt[K]))
}

# --- 3. Laço: conjunto × limite ---------------------------------------------
resultados <- list(); predicoes <- list(); eficiencia <- list()
t_inicio <- Sys.time()
for (cj in CONJUNTOS) for (L in LIMITES) {
  secao(sprintf("RSF — conjunto '%s', limite %d cm", cj, L))
  alvo_col <- paste0("alvo_", L)
  dat    <- perfil[is.finite(get(alvo_col))]
  tempo  <- dat[[alvo_col]]
  evento <- as.integer(dat$tempo_espessura >= L | dat$evento_rock == 1)
  feats  <- covariaveis(cj, L)
  xdf    <- data.frame(tempo = tempo, evento = evento, as.data.frame(dat[, ..feats]))
  kv("Perfis usados", nrow(dat)); kv("Covariaveis", length(feats))
  kv("Completos (evento=1)", sprintf("%d (%s)", sum(evento), pct(mean(evento))))
  kv("Censurados (evento=0)", sprintf("%d (%s)", sum(evento == 0), pct(mean(evento == 0))))

  rot  <- data.table(modelo = "RSF", conjunto = cj, limite = L, escala = "bruta")
  pred <- rep(NA_real_, nrow(dat)); H_dobra <- rep(NA_real_, nrow(dat)); efs <- list()
  for (f in sort(unique(dat$fold))) {
    tr <- dat$fold != f; te <- dat$fold == f
    H  <- as.numeric(quantile(tempo[tr & evento == 1], HORIZONTE_PCT))
    extra <- list(ntree = NTREE, mtry = max(1L, floor(length(feats) / 3)), nodesize = NODESIZE,
                  splitrule = SPLITRULE, nucleos = N_CORES, H = H)
    r <- rodar_medido(ajustar_rsf, prever_rsf,
                      tr = list(x = xdf[tr, , drop = FALSE]),
                      te = list(x = xdf[te, , drop = FALSE]),
                      extra = extra, isolar = ISOLAR)
    pred[te] <- r$pred; H_dobra[te] <- H
    efs[[f]] <- cbind(rot, fold = f, n_treino = sum(tr), r$eficiencia)
    cat(sprintf("  dobra %2d: H = %.0f g/m2 | ajuste %.1f s | memoria %.0f MB\n",
                f, H, r$eficiencia$tempo_ajuste_s, r$eficiencia$mem_pico_mb))
  }
  eficiencia[[length(eficiencia) + 1]] <- rbindlist(efs)

  uc <- evento == 1
  res <- rbind(
    data.table(rot, avaliacao = "completos",      metricas_resumo(tempo[uc], pred[uc])),
    data.table(rot, avaliacao = "todos_vs_alvoL", metricas_resumo(tempo, pred)))
  print(res[, .(avaliacao, n, rmse = round(rmse), mae = round(mae), ccc = round(ccc, 3),
                vies = round(vies))])
  kv("Perfis completos acima de H (truncados)", sprintf("%d (%s)",
     sum(tempo[uc] > H_dobra[uc]), pct(mean(tempo[uc] > H_dobra[uc]))))
  resultados[[length(resultados) + 1]] <- res
  predicoes[[length(predicoes) + 1]] <- data.table(
    rot, id = dat$id, fold = dat$fold, evento = evento, obs = tempo, pred = pred, H = H_dobra)

  g <- fig_obs_pred(tempo[uc], pred[uc], cor = CORES_MODELO[["RSF"]])
  salvar_figura(g, sprintf("04_rsf_obs_vs_pred_%dcm_%s.png", L, cj),
                largura_cm = 8, altura_cm = 8, pasta = dir_fig)
}

# --- 4. Consolidação e gravação ----------------------------------------------
secao("Resultados consolidados (RSF, perfis completos)")
tab <- rbindlist(resultados)
print(tab[avaliacao == "completos", .(conjunto, limite, n, rmse = round(rmse), mae = round(mae),
                                      ccc = round(ccc, 3), vies = round(vies), r2 = round(r2, 3))])
fwrite(tab, file.path(dir_tab, "04_rsf.csv"))
fwrite(rbindlist(predicoes), file.path(dir_tab, "04_rsf_pred.csv"))

secao("Eficiencia computacional (media entre dobras)")
ef_dobras <- rbindlist(eficiencia)
ef <- resumir_eficiencia(copy(ef_dobras), por = c("modelo", "conjunto", "limite", "escala"))
print(ef[, .(conjunto, limite, tempo_ajuste_s, tempo_predicao_s, cpu_ajuste_s,
             razao_cpu, mem_pico_mb, mem_incremento_mb)])
fwrite(ef_dobras, file.path(dir_tab, "04_eficiencia_dobras.csv"))
fwrite(ef, file.path(dir_tab, "04_eficiencia.csv"))

secao("Comparacao com o RF do 03 (mesmas dobras, perfis completos)")
arq03 <- file.path(dir_tab, "03_baseline_rf.csv")
if (file.exists(arq03)) {
  rf <- fread(arq03)[avaliacao == "completos" & escala == "bruta",
                     .(conjunto, limite, rmse_RF = round(rmse), ccc_RF = round(ccc, 3), vies_RF = round(vies))]
  cmp <- merge(rf, tab[avaliacao == "completos", .(conjunto, limite, rmse_RSF = round(rmse),
               ccc_RSF = round(ccc, 3), vies_RSF = round(vies))], by = c("conjunto", "limite"))
  print(cmp)
}
kv("Tempo total do script", sprintf("%.1f min", as.numeric(difftime(Sys.time(), t_inicio, units = "mins"))))
