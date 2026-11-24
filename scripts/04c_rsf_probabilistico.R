# =============================================================================
# 04c_rsf_probabilistico.R  —  Saída probabilística do Random Survival Forest
# Autor: Felipe Brun Vergani (2026)
# TCC: Aprendizado de Máquina na Modelagem de Dados Censurados (estoque de COS)
# -----------------------------------------------------------------------------
# O 04 usa do RSF apenas a predição pontual (média restrita até o p95). Este
# script descreve e avalia a predição probabilística, a curva
# S(s | x) = P(estoque até L > s | x).
#
# Ajusta um RSF por limite com todos os perfis e a mesma configuração do 04
# (conjunto ampliado, 500 árvores, mtry = p/3, nodesize 15, log-rank). As
# curvas usadas são as fora da amostra (out-of-bag): cada perfil recebe a curva
# apenas das árvores que não o usaram no treino. Não é uma validação espacial
# (essa está no 04); o objetivo é descrever e avaliar a saída probabilística.
#
# Resultados:
#   - curvas S(s | x) de 5 perfis de exemplo (3 completos com estoque baixo,
#     médio e alto e 2 censurados), com o estoque observado marcado;
#   - percentual de perfis cuja curva não chega a 0,5 (mediana indefinida) e
#     distribuição de S(tau | x), com tau = p95 dos estoques completos;
#   - índice de concordância de Harrell (fora da amostra);
#   - escore de Brier com pesos IPCW (Graf et al., 1999) em 3 limiares de
#     estoque (quartis dos completos), comparado com a curva de Kaplan-Meier sem
#     covariáveis. Habilidade = 1 - Brier_RSF / Brier_KM; valores acima de 0
#     indicam que as covariáveis melhoram a probabilidade prevista.
# Entradas: data/processed/perfil_sobrevivencia.rds, meta_preditores.rds, ambiente.rds
# Saídas:   outputs/tabelas/04c_rsf_probabilistico.csv   resumo por limite
#           outputs/tabelas/04c_brier.csv                Brier por limiar
#           outputs/tabelas/04c_curvas_exemplo.csv       curvas dos perfis de exemplo
#           outputs/tabelas/04c_pontos_exemplo.csv, 04c_dist_tau.csv
#           outputs/figuras_finais/fig_4-2_rsf_curvas.png
#           outputs/logs/04c_rsf_probabilistico.log
# =============================================================================

# --- 0. Preparação -----------------------------------------------------------
pacotes <- c("here", "data.table", "survival", "randomForestSRC", "ggplot2", "patchwork")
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
here::i_am("scripts/04c_rsf_probabilistico.R")
library(here); library(data.table); library(survival); library(ggplot2); library(patchwork)
suppressPackageStartupMessages(library(randomForestSRC))   # o rfsrc procura a função 'Surv' pelo nome
source(here("R", "tema_figuras.R"))
source(here("R", "log.R"))
iniciar_log("04c_rsf_probabilistico")   # copia a saída do Console em outputs/logs/

dir_tab <- here("outputs", "tabelas"); dir_ff <- here("outputs", "figuras_finais")
dir.create(dir_ff, showWarnings = FALSE, recursive = TRUE)
.linha <- function(ch = "=", n = 78) cat(strrep(ch, n), "\n", sep = "")
secao  <- function(txt) { cat("\n"); .linha("="); cat("  ", toupper(txt), "\n", sep = ""); .linha("=") }
kv     <- function(k, v) cat(sprintf("  %-46s %s\n", paste0(k, ":"), v))
pct    <- function(x) sprintf("%.1f%%", 100 * x)
options(width = 200)

# --- Configuração (igual à do 04) --------------------------------------------
set.seed(2026)
LIMITES   <- c(30, 100)
NTREE     <- 500
NODESIZE  <- 15
SPLITRULE <- "logrank"
TAU_PCT   <- 0.95          # horizonte da média restrita (igual ao 04)
LIMIARES  <- c(0.25, 0.50, 0.75)   # quantis dos estoques completos usados como limiares do Brier
G_FLOOR   <- 0.05          # valor mínimo da curva de censura nos pesos do Brier
amb_rds <- here("data", "processed", "ambiente.rds")
N_CORES <- if (file.exists(amb_rds)) readRDS(amb_rds)$N_CORES else
             max(1L, parallel::detectCores() - 1L)
options(rf.cores = N_CORES, mc.cores = 1)

# --- 1. Dados ----------------------------------------------------------------
secao("1. Carregar dados")
perfil <- readRDS(here("data", "processed", "perfil_sobrevivencia.rds"))
meta   <- readRDS(here("data", "processed", "meta_preditores.rds"))
stopifnot(!is.null(meta$cumulativas))
flags <- grep("^flag_na_", names(perfil), value = TRUE)
kv("Perfis", nrow(perfil)); kv("Nucleos (N_CORES)", N_CORES)

# Valor de uma curva em escada (colunas = tempos 'tt') no ponto s, para cada linha
S_em <- function(S, tt, s) {
  i <- findInterval(s, tt)
  if (length(s) == 1) { if (i == 0) rep(1, nrow(S)) else S[, i] }
  else { v <- rep(1, nrow(S)); k <- i > 0; v[k] <- S[cbind(which(k), i[k])]; v }
}

resumo <- list(); brier <- list(); curvas <- list(); dist_tau <- list(); pontos <- list()
t_inicio <- Sys.time()
for (L in LIMITES) {
  secao(sprintf("RSF — limite %d cm (conjunto ampliado, todos os perfis)", L))
  alvo_col <- paste0("alvo_", L)
  dat    <- perfil[is.finite(get(alvo_col))]
  tempo  <- dat[[alvo_col]]
  evento <- as.integer(dat$tempo_espessura >= L | dat$evento_rock == 1)
  feats  <- c(meta$preditores, meta$cumulativas[[as.character(L)]], flags)
  xdf    <- data.frame(tempo = tempo, evento = evento, as.data.frame(dat[, ..feats]))
  kv("Perfis / covariaveis", sprintf("%d / %d", nrow(dat), length(feats)))
  kv("Censurados", pct(mean(evento == 0)))

  t0 <- Sys.time()
  m <- rfsrc(Surv(tempo, evento) ~ ., data = xdf, ntree = NTREE,
             mtry = max(1L, floor(length(feats) / 3)), nodesize = NODESIZE,
             splitrule = SPLITRULE, importance = "none", seed = -2026)
  kv("Tempo de ajuste", sprintf("%.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  S  <- m$survival.oob; tt <- m$time.interest
  ok <- stats::complete.cases(S)                       # perfis sem árvore fora da amostra (raros)
  kv("Perfis com curva OOB", sprintf("%d de %d", sum(ok), length(ok)))
  er <- m$err.rate[!is.na(m$err.rate)]
  c_harrell <- 1 - er[length(er)]
  tau <- as.numeric(quantile(tempo[evento == 1], TAU_PCT))

  # --- Mediana indefinida e S(tau | x) ---------------------------------------
  S_fim <- S[, ncol(S)]                                 # valor da curva no maior tempo
  S_tau <- S_em(S, tt, tau)
  med_indef <- S_fim > 0.5
  resumo[[length(resumo) + 1]] <- data.table(
    limite = L, n = sum(ok), censura_pct = round(100 * mean(evento == 0), 1),
    c_harrell_oob = round(c_harrell, 3), tau = round(tau),
    mediana_indefinida_pct = round(100 * mean(med_indef[ok]), 1),
    mediana_indefinida_completos_pct = round(100 * mean(med_indef[ok & evento == 1]), 1),
    mediana_indefinida_censurados_pct = round(100 * mean(med_indef[ok & evento == 0]), 1),
    S_tau_mediana = round(median(S_tau[ok]), 3))
  dist_tau[[length(dist_tau) + 1]] <- data.table(limite = L, situacao = fifelse(evento == 1, "Completos", "Censurados"),
                                                 S_tau = S_tau)[ok]

  # --- Escore de Brier com pesos IPCW (Graf et al., 1999) -------------------
  km_c <- survfit(Surv(tempo, 1 - evento) ~ 1)          # curva de Kaplan-Meier da censura
  G <- function(t, antes = FALSE) {
    i <- findInterval(t, km_c$time, left.open = antes)
    pmax(ifelse(i == 0, 1, km_c$surv[pmax(i, 1)]), G_FLOOR)
  }
  km_t <- survfit(Surv(tempo, evento) ~ 1)              # curva de Kaplan-Meier sem covariáveis (referência)
  for (q in LIMIARES) {
    s  <- as.numeric(quantile(tempo[evento == 1], q))
    w  <- fifelse(tempo <= s & evento == 1, 1 / G(tempo, antes = TRUE),
          fifelse(tempo > s, 1 / G(s), 0))
    y  <- as.numeric(tempo > s)
    p_rsf <- S_em(S, tt, s)
    i_km  <- findInterval(s, km_t$time); p_km <- if (i_km == 0) 1 else km_t$surv[i_km]
    b_rsf <- sum((w * (y - p_rsf)^2)[ok]) / sum(ok)
    b_km  <- sum((w * (y - p_km)^2)[ok]) / sum(ok)
    brier[[length(brier) + 1]] <- data.table(limite = L, quantil = q, limiar_gm2 = round(s),
      brier_rsf = round(b_rsf, 4), brier_km = round(b_km, 4), habilidade = round(1 - b_rsf / b_km, 3))
  }

  # --- Curvas de exemplo -----------------------------------------------------
  pega <- function(q, ev) { c_ <- which(evento == ev & ok); c_[which.min(abs(tempo[c_] - quantile(tempo[c_], q)))] }
  ex <- c(pega(0.10, 1), pega(0.50, 1), pega(0.90, 1), pega(0.25, 0), pega(0.75, 0))
  rot <- c("Completo, estoque baixo", "Completo, estoque médio", "Completo, estoque alto",
           "Censurado, observado baixo", "Censurado, observado alto")
  smax <- as.numeric(quantile(tempo, 0.99))
  for (k in seq_along(ex)) {
    i <- ex[k]
    sel <- tt <= smax
    curvas[[length(curvas) + 1]] <- data.table(limite = L, perfil = rot[k], id = dat$id[i],
      estoque = c(0, tt[sel]), S = c(1, S[i, sel]))
    pontos[[length(pontos) + 1]] <- data.table(limite = L, perfil = rot[k], id = dat$id[i],
      observado = tempo[i], situacao = if (evento[i] == 1) "completo" else "censurado",
      S_obs = S_em(S[i, , drop = FALSE], tt, tempo[i]), tau = tau)
  }
  rm(m, S); invisible(gc(verbose = FALSE))
}

# --- 2. Resultados -------------------------------------------------------------
secao("2. Resultados")
res <- rbindlist(resumo); print(res)
fwrite(res, file.path(dir_tab, "04c_rsf_probabilistico.csv"))
cat("  c_harrell_oob: proporcao de pares de perfis ordenados corretamente (0,5 = acaso).\n")
cat("  mediana_indefinida: curva nunca chega a 0,5 -> a mediana nao existe (por isso o 04 usa a media restrita).\n")

br <- rbindlist(brier); print(br)
fwrite(br, file.path(dir_tab, "04c_brier.csv"))
cat("  habilidade > 0: a curva do RSF preve melhor que a curva sem covariaveis (Kaplan-Meier).\n")

cv <- rbindlist(curvas); pt <- rbindlist(pontos)
fwrite(cv, file.path(dir_tab, "04c_curvas_exemplo.csv"))
fwrite(pt, file.path(dir_tab, "04c_pontos_exemplo.csv"))            # pontos dos perfis de exemplo usados na figura
fwrite(rbindlist(dist_tau), file.path(dir_tab, "04c_dist_tau.csv"))  # distribuição de S(tau | x) usada no painel (b)
print(pt[, .(limite, perfil, observado = round(observado), S_obs = round(S_obs, 2))])

# --- 3. Figura -----------------------------------------------------------------
secao("3. Figura")
lim_lab <- function(L) factor(sprintf("0–%d cm", L), levels = c("0–30 cm", "0–100 cm"))
niv <- c("Completo, estoque baixo", "Completo, estoque médio", "Completo, estoque alto",
         "Censurado, observado baixo", "Censurado, observado alto")
cores_ex <- setNames(c("#56B4E9", "#0072B2", "#000000", "#E69F00", "#D55E00"), niv)
cv[, `:=`(lim = lim_lab(limite), perfil = factor(perfil, levels = niv))]
pt[, `:=`(lim = lim_lab(limite), perfil = factor(perfil, levels = niv))]
taus <- unique(pt[, .(lim, tau)])
ga <- ggplot(cv, aes(estoque, S, colour = perfil)) +
  geom_hline(yintercept = 0.5, linetype = 2, linewidth = 0.3) +
  geom_vline(data = taus, aes(xintercept = tau), linetype = 3, linewidth = 0.4, colour = "grey40") +
  geom_step(linewidth = 0.6) +
  geom_point(data = pt, aes(observado, S_obs, shape = situacao), size = 2.2, stroke = 0.8) +
  facet_wrap(~ lim, scales = "free_x") +
  scale_colour_manual(values = cores_ex) +
  scale_shape_manual(values = c(completo = 16, censurado = 2),
                     labels = c(completo = "Observado (completo)",
                                censurado = "Observado (censurado: real é maior)")) +
  scale_x_continuous(labels = num_br()) + scale_y_continuous(labels = pct_br(), limits = c(0, 1)) +
  guides(colour = guide_legend(ncol = 2, order = 1, byrow = FALSE),
         shape = guide_legend(ncol = 1, order = 2)) +
  labs(x = "Estoque de COS, s (g/m²)", y = "Probabilidade de o estoque\nser maior que s, Ŝ(s | x)",
       colour = NULL, shape = NULL) + theme_tcc(base_size = 9) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.box.just = "left",
        legend.text = element_text(size = 8), legend.key.width = unit(0.8, "cm"),
        legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(0.1, "cm"))
dt_ <- rbindlist(dist_tau)[, `:=`(lim = lim_lab(limite), situacao = factor(situacao, levels = c("Completos", "Censurados")))]
gb <- ggplot(dt_, aes(S_tau, fill = situacao)) +
  geom_histogram(binwidth = 0.05, boundary = 0, position = "identity", alpha = 0.6, colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = 0.5, linetype = 2, linewidth = 0.3) +
  facet_wrap(~ lim, scales = "free_y") +
  scale_fill_manual(values = CORES_STATUS) +
  scale_x_continuous(labels = pct_br()) + scale_y_continuous(labels = num_br()) +
  coord_cartesian(xlim = c(0, 1)) +
  labs(x = "Ŝ(τ | x): probabilidade de o estoque passar do horizonte τ (p95 dos completos)",
       y = "Número de perfis", fill = NULL) + theme_tcc(base_size = 9)
g <- (ga / gb) + plot_layout(heights = c(1.3, 1)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
salvar_figura(g, "fig_4-2_rsf_curvas.png", altura_cm = 18, pasta = dir_ff)

arq_idx <- file.path(dir_tab, "09_indice_figuras.csv")
if (file.exists(arq_idx)) {
  idx <- fread(arq_idx, encoding = "UTF-8")[arquivo != "fig_4-2_rsf_curvas.png"]
  idx <- rbind(idx, data.table(arquivo = "fig_4-2_rsf_curvas.png", secao = "2.6.3 / 4.2 / 4.7",
    legenda_sugerida = "Curvas de sobrevivência do RSF (out-of-bag) para perfis de exemplo (a) e distribuição da probabilidade de o estoque ultrapassar o horizonte τ (b); a linha tracejada indica 0,5 (mediana)"))
  fwrite(idx, arq_idx)
}
kv("Tempo total", sprintf("%.1f min", as.numeric(difftime(Sys.time(), t_inicio, units = "mins"))))
finalizar_log()
