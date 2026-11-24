# =============================================================================
# 06b_sensibilidade_gam.R  —  Sensibilidade do GAM de profundidade variável
# Autor: Felipe Brun Vergani (2026)
# TCC: Aprendizado de Máquina na Modelagem de Dados Censurados (estoque de COS)
# -----------------------------------------------------------------------------
# Por ser aditivo, o GAM do 06 tem a forma estoque(L, x) = f(L) + g(x): a
# diferença entre 30 e 100 cm é a mesma em todos os locais (a curva de acúmulo
# apenas se desloca, sem mudar de forma). Este script altera o GAM base (06,
# conjunto ampliado) em um aspecto de cada vez, permitindo curvas de acúmulo
# diferentes entre locais:
#   Base (06)              fórmula do 06, conjunto ampliado, família gaussiana
#   Prof. × COS SoilGrids  + ti(profund_inf, sg_soc_stock_100): a forma da curva
#                            depende do estoque previsto pelo SoilGrids
#   Prof. × COS e terra    + ti(prof, sg_soc_stock_100) + ti(prof, sg_terrafina_100)
#   Prof. × espaço         + ti(profund_inf, coordenadas, k = c(5, 20)): a curva
#                            varia no espaço
#   Escala log             alvo log1p(estoque) e predição expm1(): efeitos
#                            multiplicativos (a curva muda de escala por local)
#   Tweedie (log)          família tw(link = "log"): efeito multiplicativo sem
#                            transformar o alvo; aceita estoque zero
# A avaliação é igual à do 06 (perfis completos e limite inferior), com as
# mesmas dobras. Cada configuração leva cerca de 2 min, por isso o ajuste roda
# no processo principal, sem medir a memória.
# Entradas: data/processed/camada_profvar.rds, perfil_sobrevivencia.rds,
#           meta_preditores.rds, ambiente.rds
# Saídas:   outputs/tabelas/06b_sensibilidade_gam.csv, 06b_amplitude.csv
#           outputs/figuras/06b_sensib_gam.png
#           outputs/logs/06b_sensibilidade_gam.log
# =============================================================================

# --- 0. Preparação -----------------------------------------------------------
pacotes <- c("here", "data.table", "mgcv", "ggplot2")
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
here::i_am("scripts/06b_sensibilidade_gam.R")
library(here); library(data.table); library(mgcv); library(ggplot2)
source(here("R", "metricas.R"))
source(here("R", "tema_figuras.R"))
source(here("R", "log.R"))
iniciar_log("06b_sensibilidade_gam")   # copia a saída do Console em outputs/logs/

dir_tab <- here("outputs", "tabelas"); dir_fig <- here("outputs", "figuras")
.linha   <- function(ch = "=", n = 78) cat(strrep(ch, n), "\n", sep = "")
secao    <- function(txt) { cat("\n"); .linha("="); cat("  ", toupper(txt), "\n", sep = ""); .linha("=") }
kv       <- function(k, v) cat(sprintf("  %-46s %s\n", paste0(k, ":"), v))

# --- Configuração (igual à do 06) --------------------------------------------
set.seed(2026)
LIMITES    <- c(30, 100)
COVS_SUAVE <- c("altitude", "slope", "cti", "hand", "convergence", "roughness",
                "spi", "elev_stdev", "dev_magnitude", "northness", "eastness", "pcurv",
                "rockyIndex", "sandyIndex")
COVS_FATOR <- c("bioma_nome", "lulc")
K_DEPTH    <- 12
K_SPACE    <- 60
amb_rds <- here("data", "processed", "ambiente.rds")
N_CORES <- if (file.exists(amb_rds)) readRDS(amb_rds)$N_CORES else
             max(1L, parallel::detectCores() - 1L)

# --- 1. Dados ----------------------------------------------------------------
secao("1. Carregar dados")
camada <- readRDS(here("data", "processed", "camada_profvar.rds"))
perfil <- readRDS(here("data", "processed", "perfil_sobrevivencia.rds"))
meta   <- readRDS(here("data", "processed", "meta_preditores.rds"))
cum100 <- meta$cumulativas[["100"]]
for (v in COVS_FATOR) {
  lv <- union(levels(as.factor(camada[[v]])), levels(as.factor(perfil[[v]])))
  camada[, (v) := factor(get(v), levels = lv)]; perfil[, (v) := factor(get(v), levels = lv)]
}
camada[, log_estoque := log1p(soc_stock_gm2_cum_qmap)]
kv("Camadas", nrow(camada)); kv("Perfis", nrow(perfil)); kv("Nucleos", N_CORES)

# --- 2. Fórmulas -------------------------------------------------------------
suaves <- c(COVS_SUAVE, cum100)
n_uni  <- vapply(suaves, function(v) length(unique(camada[[v]][!is.na(camada[[v]])])), integer(1))
lado_direito <- paste0("s(profund_inf, k = ", K_DEPTH, ") + s(coord_x_utm, coord_y_utm, k = ", K_SPACE, ") + ",
                       paste(sprintf("s(%s)", suaves[n_uni >= 10]), collapse = " + "),
                       if (any(n_uni < 10)) paste0(" + ", paste(suaves[n_uni < 10], collapse = " + ")) else "",
                       " + ", paste(COVS_FATOR, collapse = " + "))
y <- "soc_stock_gm2_cum_qmap"
configs <- list(
  list(nome = "Base (06)",             f = paste(y, "~", lado_direito), fam = "gaussiana", log = FALSE),
  list(nome = "Prof. x COS SoilGrids", f = paste(y, "~", lado_direito,
       "+ ti(profund_inf, sg_soc_stock_100, k = c(6, 6))"), fam = "gaussiana", log = FALSE),
  list(nome = "Prof. x COS e terra",   f = paste(y, "~", lado_direito,
       "+ ti(profund_inf, sg_soc_stock_100, k = c(6, 6)) + ti(profund_inf, sg_terrafina_100, k = c(6, 6))"),
       fam = "gaussiana", log = FALSE),
  list(nome = "Prof. x espaço",        f = paste(y, "~", lado_direito,
       "+ ti(profund_inf, coord_x_utm, coord_y_utm, d = c(1, 2), k = c(5, 20))"), fam = "gaussiana", log = FALSE),
  list(nome = "Escala log",            f = paste("log_estoque ~", lado_direito), fam = "gaussiana", log = TRUE),
  list(nome = "Tweedie (log)",         f = paste(y, "~", lado_direito), fam = "tweedie", log = FALSE)
)
familia <- function(nome) switch(nome, gaussiana = gaussian(), tweedie = tw(link = "log"))

# --- 3. Validação cruzada espacial -------------------------------------------
rodar <- function(cfg) {
  pred <- list(`30` = rep(NA_real_, nrow(perfil)), `100` = rep(NA_real_, nrow(perfil)))
  t0 <- Sys.time(); conv <- TRUE
  for (f in sort(unique(perfil$fold))) {
    m <- tryCatch(
      bam(as.formula(cfg$f), data = as.data.frame(camada[fold != f]), family = familia(cfg$fam),
          discrete = TRUE, nthreads = N_CORES),
      error = function(e) { cat("    ERRO na dobra", f, ":", conditionMessage(e), "\n"); NULL })
    if (is.null(m)) { conv <- FALSE; next }
    if (!isTRUE(m$converged)) conv <- FALSE
    te <- which(perfil$fold == f)
    for (L in LIMITES) {
      nd <- as.data.frame(perfil[te]); nd$profund_inf <- L
      p <- as.numeric(predict(m, newdata = nd, type = "response"))
      if (cfg$log) p <- expm1(p)
      pred[[as.character(L)]][te] <- pmax(p, 0)
    }
  }
  minutos <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  rbindlist(lapply(LIMITES, function(L) {
    alvo <- perfil[[paste0("alvo_", L)]]
    ev   <- as.integer(perfil$tempo_espessura >= L | perfil$evento_rock == 1)
    p    <- pred[[as.character(L)]]
    ok <- is.finite(alvo) & is.finite(p); uc <- ok & ev == 1; ce <- ok & ev == 0
    mt <- metricas_resumo(alvo[uc], p[uc])
    data.table(config = cfg$nome, limite = L, n = mt$n, rmse = mt$rmse, mae = mt$mae,
               ccc = mt$ccc, vies = mt$vies, r2 = mt$r2,
               dp_pred_dp_obs = sd(p[uc]) / sd(alvo[uc]),
               viol_lim_inf_pct = 100 * mean(p[ce] < alvo[ce]),
               convergiu = conv, minutos = minutos)
  }))
}

res <- data.table()
for (cfg in configs) {
  secao(cfg$nome)
  r <- rodar(cfg)
  print(r[, .(limite, rmse = round(rmse), ccc = round(ccc, 3), vies = round(vies),
              dp_ratio = round(dp_pred_dp_obs, 2), viol_lim_inf_pct = round(viol_lim_inf_pct, 1),
              convergiu, min = round(minutos, 1))])
  res <- rbind(res, r)
  fwrite(res, file.path(dir_tab, "06b_sensibilidade_gam.csv"))     # grava após cada configuração
}

# --- 4. Resumo e figura ------------------------------------------------------
secao("Resumo (perfis completos)")
print(res[order(limite, -ccc), .(config, limite, rmse = round(rmse), ccc = round(ccc, 3),
                                 vies = round(vies), r2 = round(r2, 3),
                                 viol_lim_inf_pct = round(viol_lim_inf_pct, 1), convergiu)])
amp <- res[, .(rmse_min = round(min(rmse)), rmse_max = round(max(rmse)),
               amplitude_rmse_pct = round(100 * (max(rmse) - min(rmse)) / min(rmse), 1),
               ccc_min = round(min(ccc), 3), ccc_max = round(max(ccc), 3)), by = limite]
print(amp); fwrite(amp, file.path(dir_tab, "06b_amplitude.csv"))

d <- copy(res)[, `:=`(lim = factor(sprintf("0–%d cm", limite), levels = c("0–30 cm", "0–100 cm")),
                      ref = config == "Base (06)")]
g <- ggplot(d, aes(reorder(config, ccc), ccc, fill = ref)) +
  geom_col(width = 0.65) + coord_flip() + facet_wrap(~ lim) +
  geom_text(aes(label = num_br(accuracy = 0.001)(ccc)), hjust = 1.1, colour = "white",
            size = 2.8, family = FONTE_FIG) +
  scale_fill_manual(values = c(`TRUE` = CORES_MODELO[["GAM"]], `FALSE` = "grey60"),
                    labels = c(`TRUE` = "Usado no 06", `FALSE` = "Alternativa"), breaks = c("TRUE", "FALSE")) +
  scale_y_continuous(labels = num_br(accuracy = 0.01), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Configuração do GAM", y = "CCC nos perfis completos", fill = NULL) + theme_tcc()
salvar_figura(g, "06b_sensib_gam.png", altura_cm = 9, pasta = dir_fig)
finalizar_log()
