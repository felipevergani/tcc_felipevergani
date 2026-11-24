# =============================================================================
# 04b_sensibilidade.R  —  Sensibilidade do Random Survival Forest
# Autor: Felipe Brun Vergani (2026)
# TCC: Aprendizado de Máquina na Modelagem de Dados Censurados (estoque de COS)
# -----------------------------------------------------------------------------
# Verifica se o desempenho do RSF do 04 decorre da sua configuração. Como no
# 03b, o RSF base é alterado em um parâmetro de cada vez:
#   Base (04)       500 árvores, mtry = p/3, nó mínimo 15, log-rank
#   Nó mínimo 5     folhas menores, predições menos suavizadas
#   Nó mínimo 30    folhas maiores
#   mtry = raiz(p)  menos covariáveis sorteadas por divisão
#   mtry = p/2      mais covariáveis sorteadas por divisão
# Para cada configuração, a mesma curva é convertida em estoque de quatro
# formas, como diagnóstico: média restrita até o p95 (a usada no 04), média
# restrita até o p99, mediana e quantil 0,4.
#
# Avaliação nos perfis completos e pela proporção de perfis censurados com
# predição abaixo do valor observado (violação do limite inferior). Usa o
# conjunto de covariáveis ampliado e o limite de 100 cm. Cada configuração leva
# de 50 a 90 min; os resultados são gravados após cada uma, e as configurações
# já concluídas são puladas em uma nova execução.
# Entradas: data/processed/perfil_sobrevivencia.rds, meta_preditores.rds, ambiente.rds
# Saídas:   outputs/tabelas/04b_sensibilidade.csv, 04b_amplitude.csv
#           outputs/figuras/04b_sensib_rsf.png, 04b_elos_rsf.png
# =============================================================================

# --- 0. Preparação -----------------------------------------------------------
pacotes <- c("here", "data.table", "survival", "randomForestSRC", "ggplot2")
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
here::i_am("scripts/04b_sensibilidade.R")
library(here); library(data.table); library(survival); library(randomForestSRC); library(ggplot2)
source(here("R", "metricas.R"))
source(here("R", "tema_figuras.R"))

dir_tab <- here("outputs", "tabelas"); dir_fig <- here("outputs", "figuras")
dir.create(dir_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_fig, showWarnings = FALSE, recursive = TRUE)
.linha   <- function(ch = "=", n = 78) cat(strrep(ch, n), "\n", sep = "")
secao    <- function(txt) { cat("\n"); .linha("="); cat("  ", toupper(txt), "\n", sep = ""); .linha("=") }
kv       <- function(k, v) cat(sprintf("  %-46s %s\n", paste0(k, ":"), v))

# --- Configuração -------------------------------------------------------------
set.seed(2026)
LIMITES_SENS <- c(100)          # limites avaliados (incluir 30 cm quase dobra o tempo)
CONJUNTO     <- "ampliado"
RECOMECAR    <- FALSE           # TRUE: apaga os resultados anteriores e refaz todas as configurações
amb_rds <- here("data", "processed", "ambiente.rds")
N_CORES <- if (file.exists(amb_rds)) readRDS(amb_rds)$N_CORES else
             max(1L, parallel::detectCores() - 1L)
options(rf.cores = N_CORES, mc.cores = 1)

base <- list(nome = "Base (04)", ntree = 500, mtry = "p3", nodesize = 15, splitrule = "logrank")
configs <- list(
  base,
  modifyList(base, list(nome = "Nó mínimo 5",  nodesize = 5)),
  modifyList(base, list(nome = "Nó mínimo 30", nodesize = 30)),
  modifyList(base, list(nome = "mtry = √p",    mtry = "sqrt")),
  modifyList(base, list(nome = "mtry = p/2",   mtry = "p2")),
  # As regras de divisão bs.gradient e logrankscore foram testadas e retiradas pelo
  # custo computacional: a bs.gradient levou cerca de 218 min por dobra (cerca de
  # 36 h para as 10 dobras em 100 cm), e a logrankscore não concluiu a primeira
  # dobra em mais de 60 min (a log-rank leva cerca de 6 min por dobra).
  NULL
)
configs <- Filter(Negate(is.null), configs)
ELOS <- c("rmst_p95", "rmst_p99", "mediana", "quantil_0.4")

# --- 1. Dados ----------------------------------------------------------------
secao("1. Carregar dados")
perfil <- readRDS(here("data", "processed", "perfil_sobrevivencia.rds"))
meta   <- readRDS(here("data", "processed", "meta_preditores.rds"))
stopifnot(!is.null(meta$cumulativas))                       # confere se o 02_preprocess.R gerou os metadados das cumulativas
flags_todas <- grep("^flag_na_", names(perfil), value = TRUE)
covariaveis <- function(L) c(meta$preditores, meta$cumulativas[[as.character(L)]], flags_todas)
kv("Perfis", nrow(perfil)); kv("Nucleos (N_CORES)", N_CORES)
kv("Configuracoes", length(configs)); kv("Limites", paste(LIMITES_SENS, collapse = ", "))

# --- 2. Funções de conversão da curva em estoque ----------------------------
ordenar <- function(S, tt) { o <- order(tt); list(S = S[, o, drop = FALSE], tt = tt[o]) }
rmst <- function(S, tt, H) {                                 # integral de 0 a H de S(s|x)
  sel <- tt <= H; tt <- tt[sel]; S <- S[, sel, drop = FALSE]
  K <- length(tt); if (K == 0) return(rep(H, nrow(S)))
  area <- rep(tt[1], nrow(S))
  if (K >= 2) area <- area + as.numeric(S[, 1:(K - 1), drop = FALSE] %*% diff(tt))
  as.numeric(area + S[, K] * max(0, H - tt[K]))
}
quantil <- function(S, tt, nivel) {                          # menor s com S(s|x) <= nivel
  abaixo <- S <= nivel
  idx <- max.col(abaixo, ties.method = "first")
  tem <- abaixo[cbind(seq_len(nrow(S)), idx)]
  out <- tt[idx]; out[!tem] <- NA_real_; out
}
resolver_mtry <- function(m, p) switch(m, sqrt = floor(sqrt(p)), p3 = floor(p / 3), p2 = floor(p / 2))

# --- 3. Uma configuração em um limite: métricas por forma de conversão -------
rodar <- function(cfg, L) {
  alvo_col <- paste0("alvo_", L)
  dat    <- perfil[is.finite(get(alvo_col))]
  tempo  <- dat[[alvo_col]]
  evento <- as.integer(dat$tempo_espessura >= L | dat$evento_rock == 1)
  feats  <- covariaveis(L)
  xdf    <- data.frame(tempo = tempo, evento = evento, as.data.frame(dat[, ..feats]),
                       check.names = FALSE)
  form   <- as.formula(paste("Surv(tempo, evento) ~", paste0("`", feats, "`", collapse = " + ")))
  pred   <- matrix(NA_real_, nrow(dat), length(ELOS), dimnames = list(NULL, ELOS))
  t0 <- Sys.time()
  for (f in sort(unique(dat$fold))) {
    tr <- dat$fold != f; te <- dat$fold == f
    m  <- rfsrc(form, data = xdf[tr, , drop = FALSE], ntree = cfg$ntree,
                mtry = max(1L, resolver_mtry(cfg$mtry, length(feats))),
                nodesize = cfg$nodesize, splitrule = cfg$splitrule,
                importance = "none", seed = -2026)
    pr <- predict(m, newdata = xdf[te, feats, drop = FALSE])
    c_ <- ordenar(pr$survival, pr$time.interest)
    comp_tr <- tempo[tr & evento == 1]
    pred[te, "rmst_p95"]    <- rmst(c_$S, c_$tt, quantile(comp_tr, 0.95))
    pred[te, "rmst_p99"]    <- rmst(c_$S, c_$tt, quantile(comp_tr, 0.99))
    pred[te, "mediana"]     <- quantil(c_$S, c_$tt, 0.5)
    pred[te, "quantil_0.4"] <- quantil(c_$S, c_$tt, 0.4)
    rm(m, pr); invisible(gc())
    cat(sprintf("    dobra %2d concluida (%.1f min acumulados)\n", f,
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  uc <- evento == 1; ce <- evento == 0
  rbindlist(lapply(ELOS, function(e) {
    p  <- pred[, e]; ok <- uc & is.finite(p)
    mt <- metricas_resumo(tempo[ok], p[ok])
    data.table(config = cfg$nome, limite = L, elo = e, n = mt$n,
               cobertura = round(mean(is.finite(p[uc])), 3),
               rmse = mt$rmse, mae = mt$mae, ccc = mt$ccc, vies = mt$vies, r2 = mt$r2,
               dp_pred_dp_obs = sd(p[ok]) / sd(tempo[ok]),
               viol_lim_inf_pct = 100 * mean(p[ce] < tempo[ce], na.rm = TRUE),
               minutos = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  }))
}

# --- 4. Laço com gravação após cada configuração ----------------------------
arq <- file.path(dir_tab, "04b_sensibilidade.csv")
if (RECOMECAR && file.exists(arq)) file.remove(arq)
res <- if (file.exists(arq)) fread(arq, encoding = "UTF-8") else data.table()
t_inicio <- Sys.time()
for (L in LIMITES_SENS) for (cfg in configs) {
  if (nrow(res) && any(res$config == cfg$nome & res$limite == L)) {
    kv(sprintf("Ja pronta: %s (%d cm)", cfg$nome, L), "pulando"); next
  }
  secao(sprintf("RSF — %s — %d cm", cfg$nome, L))
  r <- rodar(cfg, L)
  print(r[, .(elo, rmse = round(rmse), ccc = round(ccc, 3), vies = round(vies),
              dp_ratio = round(dp_pred_dp_obs, 2), viol_lim_inf_pct = round(viol_lim_inf_pct, 1))])
  res <- rbind(res, r, fill = TRUE)
  fwrite(res, arq)                                           # grava após cada configuração
}

# --- 5. Resumo ---------------------------------------------------------------
secao("Resultado — elo oficial (rmst_p95), perfis completos")
of <- res[elo == "rmst_p95"]
print(of[order(limite, rmse), .(config, limite, rmse = round(rmse), ccc = round(ccc, 3),
                                vies = round(vies), dp_ratio = round(dp_pred_dp_obs, 2),
                                viol_lim_inf_pct = round(viol_lim_inf_pct, 1), min = round(minutos))])
secao("Diagnostico dos elos (configuracao base)")
print(res[config == base$nome, .(limite, elo, cobertura, rmse = round(rmse), ccc = round(ccc, 3),
                                 vies = round(vies), viol_lim_inf_pct = round(viol_lim_inf_pct, 1))])

amp <- of[, .(rmse_min = round(min(rmse)), rmse_max = round(max(rmse)),
              amplitude_rmse_pct = round(100 * (max(rmse) - min(rmse)) / min(rmse), 1),
              ccc_min = round(min(ccc), 3), ccc_max = round(max(ccc), 3)), by = limite]
print(amp); fwrite(amp, file.path(dir_tab, "04b_amplitude.csv"))
kv("Tempo desta rodada", sprintf("%.1f h", as.numeric(difftime(Sys.time(), t_inicio, units = "hours"))))

# --- 6. Figuras --------------------------------------------------------------
rot_lim <- function(L) factor(sprintf("0–%d cm", L), levels = sprintf("0–%d cm", c(30, 100)))
d1 <- copy(of)[, `:=`(lim = rot_lim(limite), ref = config == base$nome)]
g1 <- ggplot(d1, aes(reorder(config, -ccc), ccc, fill = ref)) +
  geom_col(width = 0.65) + coord_flip() + facet_wrap(~ lim) +
  geom_text(aes(label = num_br(accuracy = 0.001)(ccc)), hjust = 1.1, colour = "white",
            size = 2.8, family = FONTE_FIG) +
  scale_fill_manual(values = c(`TRUE` = CORES_MODELO[["RSF"]], `FALSE` = "grey60"),
                    labels = c(`TRUE` = "Usado no 04", `FALSE` = "Alternativa"), breaks = c("TRUE", "FALSE")) +
  scale_y_continuous(labels = num_br(accuracy = 0.01), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Configuração do RSF", y = "CCC nos perfis completos", fill = NULL) + theme_tcc()
salvar_figura(g1, "04b_sensib_rsf.png", altura_cm = 9, pasta = dir_fig)

d2 <- res[config == base$nome][, lim := rot_lim(limite)]
rot_elo <- c(rmst_p95 = "Média restrita\naté o p95", rmst_p99 = "Média restrita\naté o p99",
             mediana = "Mediana", quantil_0.4 = "Quantil 0,4")
d2[, elo_rot := factor(rot_elo[elo], levels = rot_elo)]
g2 <- ggplot(d2, aes(elo_rot, vies, fill = elo == "rmst_p95")) +
  geom_col(width = 0.6) + geom_hline(yintercept = 0, linewidth = 0.3) + facet_wrap(~ lim) +
  scale_fill_manual(values = c(`TRUE` = CORES_MODELO[["RSF"]], `FALSE` = "grey60"), guide = "none") +
  scale_y_continuous(labels = num_br()) +
  labs(x = "Forma de converter a curva em estoque", y = "Viés nos perfis completos (g/m²)") + theme_tcc()
salvar_figura(g2, "04b_elos_rsf.png", altura_cm = 8, pasta = dir_fig)
