# =============================================================================
# 05_ipc_rf.R  —  Random Forest de regressão com pesos IPCW (IPC-RF)
# Autor: Felipe Brun Vergani (2026)
# TCC: Aprendizado de Máquina na Modelagem de Dados Censurados (estoque de COS)
# -----------------------------------------------------------------------------
# Método de van der Westhuizen et al. (2024), independente do modelo: mantém o
# RF de regressão e corrige o viés da censura ponderando os perfis completos
# pelo inverso da probabilidade de não serem censurados (1 / G-hat).
#
# Estrutura de censura (igual à do 04):
#   tempo  = estoque observado até L
#   evento = 1 se completo (atingiu L ou a rocha antes de L);
#            0 se censurado à direita (amostragem parou antes de L sem rocha)
#
# Pesos IPCW, estimados em cada dobra apenas com o treino:
#   1. G-hat(t) = P(não ser censurado antes de acumular o estoque t), curva de
#      Kaplan-Meier da censura, Surv(tempo, 1 - evento), sem covariáveis.
#   2. Peso do perfil completo i: w_i = 1 / G-hat(Y_i-), com G avaliado logo
#      antes de Y_i; G-hat tem valor mínimo de 0,05 e os pesos são truncados no
#      percentil 99. Os perfis censurados recebem peso zero (não entram no ajuste).
#   3. RF de regressão nos perfis completos com case.weights = w (no ranger, os
#      pesos são as probabilidades de sorteio no bootstrap).
# Para isolar o efeito da ponderação, o mesmo RF é ajustado nos perfis
# completos sem pesos ("RF casos completos").
# Segundo van der Westhuizen et al. (2024), o ganho do IPCW diminui quando a
# censura passa de cerca de 60%; no limite de 100 cm a censura é de cerca de 65%.
# -----------------------------------------------------------------------------
# Demais definições iguais às do 03 e do 04: dois conjuntos de covariáveis,
# mesmas dobras, 500 árvores, mtry = p/3, N_CORES núcleos, métricas nos perfis
# completos e eficiência medida por dobra em processo separado (incluindo a
# estimação de G-hat e dos pesos).
# Entradas: data/processed/perfil_sobrevivencia.rds, meta_preditores.rds, ambiente.rds
# Saídas:   outputs/tabelas/05_ipc_rf.csv, 05_ipc_rf_pred.csv,
#           05_eficiencia.csv, 05_eficiencia_dobras.csv, 05_pesos.csv
#           outputs/figuras/05_ipc_rf_obs_vs_pred_*.png
# =============================================================================

# --- 0. Preparação -----------------------------------------------------------
pacotes <- c("here", "data.table", "survival", "ranger", "ggplot2", "callr", "ps")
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
here::i_am("scripts/05_ipc_rf.R")
library(here); library(data.table); library(ggplot2)
source(here("R", "metricas.R"))
source(here("R", "eficiencia.R"))
source(here("R", "tema_figuras.R"))
source(here("R", "log.R"))
iniciar_log("05_ipc_rf")   # copia a saída do Console em outputs/logs/05_ipc_rf.log

dir_tab <- here("outputs", "tabelas"); dir_fig <- here("outputs", "figuras")
dir.create(dir_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_fig, showWarnings = FALSE, recursive = TRUE)
.linha   <- function(ch = "=", n = 78) cat(strrep(ch, n), "\n", sep = "")
secao    <- function(txt) { cat("\n"); .linha("="); cat("  ", toupper(txt), "\n", sep = ""); .linha("=") }
kv       <- function(k, v) cat(sprintf("  %-46s %s\n", paste0(k, ":"), v))
pct      <- function(x) sprintf("%.1f%%", 100 * x)

# --- Configuração -------------------------------------------------------------
set.seed(2026)
LIMITES   <- c(30, 100)
CONJUNTOS <- c("ampliado", "base")
NTREE     <- 500
G_FLOOR   <- 0.05     # valor mínimo de G-hat (evita divisão por valores próximos de 0)
W_TRUNC_Q <- 0.99     # quantil de truncamento dos pesos
ISOLAR    <- TRUE     # TRUE: ajuste em processo separado (mede a memória)
amb_rds <- here("data", "processed", "ambiente.rds")
N_CORES <- if (file.exists(amb_rds)) readRDS(amb_rds)$N_CORES else
             max(1L, parallel::detectCores() - 1L)

# --- 1. Dados ----------------------------------------------------------------
secao("1. Carregar dados")
perfil <- readRDS(here("data", "processed", "perfil_sobrevivencia.rds"))
meta   <- readRDS(here("data", "processed", "meta_preditores.rds"))
stopifnot(!is.null(meta$cumulativas), !is.null(meta$preditores_base))   # confere se o 02_preprocess.R gerou os metadados dos dois conjuntos
flags_todas <- grep("^flag_na_", names(perfil), value = TRUE)
covariaveis <- function(conjunto, L) {          # mesma seleção de covariáveis do 03 e do 04
  if (conjunto == "ampliado")
    c(meta$preditores, meta$cumulativas[[as.character(L)]], flags_todas)
  else
    c(meta$preditores_base, setdiff(flags_todas, "flag_na_soilgrids"))
}
kv("Perfis", nrow(perfil)); kv("Nucleos (N_CORES)", N_CORES)

# --- 2. Funções (executadas em processo separado) ---------------------------
# tr$x: covariáveis do treino; tr$tempo e tr$evento: estrutura de sobrevivência
# extra$ponderar: TRUE = IPC-RF; FALSE = RF de casos completos (mesmo RF, sem pesos)
ajustar_ipc <- function(tr, extra) {
  comp <- tr$evento == 1
  w <- NULL
  if (extra$ponderar) {
    km <- survival::survfit(survival::Surv(tr$tempo, 1 - tr$evento) ~ 1)
    # G-hat(Y-): sobrevivência da censura logo antes de Y (left.open = TRUE)
    idx <- findInterval(tr$tempo[comp], km$time, left.open = TRUE)
    g   <- ifelse(idx == 0, 1, km$surv[pmax(idx, 1)])
    w   <- 1 / pmax(g, extra$g_floor)
    w   <- pmin(w, stats::quantile(w, extra$w_trunc))
  }
  m <- ranger::ranger(x = tr$x[comp, , drop = FALSE], y = tr$tempo[comp],
                      num.trees = extra$ntree, mtry = extra$mtry, case.weights = w,
                      num.threads = extra$nucleos, respect.unordered.factors = "order",
                      seed = 2026)
  m$pesos_resumo <- if (is.null(w)) NULL else
    c(w_max = max(w), w_mediana = stats::median(w), n_efetivo = sum(w)^2 / sum(w^2), n = length(w))
  m
}
prever_ipc <- function(mod, te, extra) {
  list(pred = predict(mod, te$x, num.threads = extra$nucleos)$predictions,
       pesos = mod$pesos_resumo)
}

# --- 3. Laço: conjunto × limite × ajuste ------------------------------------
resultados <- list(); predicoes <- list(); eficiencia <- list(); pesos <- list()
t_inicio <- Sys.time()
for (cj in CONJUNTOS) for (L in LIMITES) {
  secao(sprintf("IPC-RF — conjunto '%s', limite %d cm", cj, L))
  alvo_col <- paste0("alvo_", L)
  dat    <- perfil[is.finite(get(alvo_col))]
  tempo  <- dat[[alvo_col]]
  evento <- as.integer(dat$tempo_espessura >= L | dat$evento_rock == 1)
  feats  <- covariaveis(cj, L)
  X      <- as.data.frame(dat[, ..feats])
  kv("Perfis usados", nrow(dat)); kv("Covariaveis", length(feats))
  kv("Completos (evento=1)", sprintf("%d (%s)", sum(evento), pct(mean(evento))))
  if (mean(evento == 0) > 0.60) kv("AVISO", "censura > 60% (regime de fronteira do IPCW)")

  for (aj in c("IPC-RF", "RF casos completos")) {
    rot  <- data.table(modelo = aj, conjunto = cj, limite = L, escala = "bruta")
    pred <- rep(NA_real_, nrow(dat)); efs <- list()
    for (f in sort(unique(dat$fold))) {
      tr <- dat$fold != f; te <- dat$fold == f
      extra <- list(ponderar = aj == "IPC-RF", ntree = NTREE,
                    mtry = max(1L, floor(length(feats) / 3)), nucleos = N_CORES,
                    g_floor = G_FLOOR, w_trunc = W_TRUNC_Q)
      r <- rodar_medido(ajustar_ipc, prever_ipc,
                        tr = list(x = X[tr, , drop = FALSE], tempo = tempo[tr], evento = evento[tr]),
                        te = list(x = X[te, , drop = FALSE]),
                        extra = extra, isolar = ISOLAR)
      pred[te] <- r$pred$pred
      efs[[f]] <- cbind(rot, fold = f, n_treino = sum(tr), r$eficiencia)
      if (!is.null(r$pred$pesos))
        pesos[[length(pesos) + 1]] <- data.table(conjunto = cj, limite = L, fold = f,
                                                 t(round(r$pred$pesos, 2)))
    }
    eficiencia[[length(eficiencia) + 1]] <- rbindlist(efs)

    uc <- evento == 1; ce <- evento == 0
    res <- data.table(rot, avaliacao = "completos", metricas_resumo(tempo[uc], pred[uc]),
                      viol_lim_inf_pct = 100 * mean(pred[ce] < tempo[ce]))
    print(res[, .(modelo, n, rmse = round(rmse), mae = round(mae), ccc = round(ccc, 3),
                  vies = round(vies), viol_lim_inf_pct = round(viol_lim_inf_pct, 1))])
    resultados[[length(resultados) + 1]] <- res
    predicoes[[length(predicoes) + 1]] <- data.table(
      rot, id = dat$id, fold = dat$fold, evento = evento, obs = tempo, pred = pred)

    if (aj == "IPC-RF") {
      g <- fig_obs_pred(tempo[uc], pred[uc], cor = CORES_MODELO[["IPC-RF"]])
      salvar_figura(g, sprintf("05_ipc_rf_obs_vs_pred_%dcm_%s.png", L, cj),
                    largura_cm = 8, altura_cm = 8, pasta = dir_fig)
    }
  }
}

# --- 4. Consolidação e gravação ----------------------------------------------
secao("Resultados consolidados (perfis completos)")
tab <- rbindlist(resultados)
print(tab[, .(modelo, conjunto, limite, rmse = round(rmse), ccc = round(ccc, 3),
              vies = round(vies), viol_lim_inf_pct = round(viol_lim_inf_pct, 1))])
fwrite(tab, file.path(dir_tab, "05_ipc_rf.csv"))
fwrite(rbindlist(predicoes), file.path(dir_tab, "05_ipc_rf_pred.csv"))

secao("Pesos IPCW (por dobra)")
pw <- rbindlist(pesos)
print(pw[, .(w_max = round(median(w_max), 1), w_mediana = round(median(w_mediana), 2),
             n_efetivo = round(median(n_efetivo)), n = round(median(n))), by = .(conjunto, limite)])
fwrite(pw, file.path(dir_tab, "05_pesos.csv"))
cat("  n_efetivo = (soma w)^2 / soma(w^2): quantos perfis 'valem' depois da ponderacao.\n")

secao("Eficiencia computacional (media entre dobras)")
ef_dobras <- rbindlist(eficiencia)
ef <- resumir_eficiencia(copy(ef_dobras), por = c("modelo", "conjunto", "limite", "escala"))
print(ef[, .(modelo, conjunto, limite, tempo_ajuste_s, tempo_predicao_s, razao_cpu, mem_pico_mb)])
fwrite(ef_dobras, file.path(dir_tab, "05_eficiencia_dobras.csv"))
fwrite(ef, file.path(dir_tab, "05_eficiencia.csv"))
kv("Tempo total do script", sprintf("%.1f min", as.numeric(difftime(Sys.time(), t_inicio, units = "mins"))))
finalizar_log()
