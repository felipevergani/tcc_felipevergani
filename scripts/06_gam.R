# =============================================================================
# 06_gam.R  —  GAM de profundidade variável (de Sousa Mendes et al., 2025)
# Autor: Felipe Brun Vergani (2026)
# TCC: Aprendizado de Máquina na Modelagem de Dados Censurados (estoque de COS)
# -----------------------------------------------------------------------------
# Modela o estoque cumulativo no nível de camada, com a profundidade inferior
# (profund_inf) como covariável suave. O estoque de 0-L é previsto avaliando o
# modelo em profund_inf = L. Não usa a estrutura de sobrevivência: as camadas
# dos perfis rasos também entram no ajuste, pois cada camada é uma observação
# exata do estoque até a sua profundidade.
#
# Dados: camada_profvar.rds (uma linha por camada, com as covariáveis do perfil)
#   alvo   = soc_stock_gm2_cum_qmap
#   termos = s(profund_inf) + s(coordenadas UTM) + s() das covariáveis contínuas
#            + fatores (bioma e uso do solo)
# Um GAM por dobra (mgcv::bam, discrete = TRUE) gera as predições nos dois
# limites (30 e 100 cm).
# -----------------------------------------------------------------------------
# Demais definições iguais às do 03, 04 e 05: mesmas dobras espaciais, métricas
# nos perfis completos, métrica do limite inferior, N_CORES núcleos, eficiência
# por dobra em processo separado e predições de todos os perfis gravadas.
# Conjuntos de covariáveis (o GAM não comporta 89 termos suaves):
#   base     = conjunto de terreno e contexto (14 termos suaves) + 2 fatores
#   ampliado = base + 5 cumulativas do SoilGrids até 100 cm (sg_*_100) como s().
#              As de 100 cm descrevem o perfil inteiro e servem aos dois
#              limites, já que um mesmo modelo prevê 30 e 100 cm.
# Como um ajuste por dobra serve aos dois limites, a eficiência é registrada
# com limite = "30+100".
# Entradas: data/processed/camada_profvar.rds, perfil_sobrevivencia.rds,
#           meta_preditores.rds, ambiente.rds
# Saídas:   outputs/tabelas/06_gam.csv, 06_gam_pred.csv,
#           06_eficiencia.csv, 06_eficiencia_dobras.csv
#           outputs/figuras/06_gam_obs_vs_pred_*.png
# =============================================================================

# --- 0. Preparação -----------------------------------------------------------
pacotes <- c("here", "data.table", "mgcv", "ggplot2", "callr", "ps")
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
here::i_am("scripts/06_gam.R")
library(here); library(data.table); library(ggplot2)
source(here("R", "metricas.R"))
source(here("R", "eficiencia.R"))
source(here("R", "tema_figuras.R"))
source(here("R", "log.R"))
iniciar_log("06_gam")   # copia a saída do Console em outputs/logs/06_gam.log

dir_tab <- here("outputs", "tabelas"); dir_fig <- here("outputs", "figuras")
dir.create(dir_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_fig, showWarnings = FALSE, recursive = TRUE)
.linha   <- function(ch = "=", n = 78) cat(strrep(ch, n), "\n", sep = "")
secao    <- function(txt) { cat("\n"); .linha("="); cat("  ", toupper(txt), "\n", sep = ""); .linha("=") }
kv       <- function(k, v) cat(sprintf("  %-46s %s\n", paste0(k, ":"), v))
pct      <- function(x) sprintf("%.1f%%", 100 * x)

# --- Configuração -------------------------------------------------------------
set.seed(2026)
LIMITES    <- c(30, 100)
CONJUNTOS  <- c("ampliado", "base")
COVS_SUAVE <- c("altitude", "slope", "cti", "hand", "convergence", "roughness",
                "spi", "elev_stdev", "dev_magnitude", "northness", "eastness", "pcurv",
                "rockyIndex", "sandyIndex")                   # termos suaves s(): terreno e contexto
COVS_FATOR <- c("bioma_nome", "lulc")                         # termos paramétricos (fatores)
K_DEPTH    <- 12      # dimensão da base do termo de profundidade
K_SPACE    <- 60      # dimensão da base do termo espacial
ISOLAR     <- TRUE    # TRUE: ajuste em processo separado (mede a memória)
amb_rds <- here("data", "processed", "ambiente.rds")
N_CORES <- if (file.exists(amb_rds)) readRDS(amb_rds)$N_CORES else
             max(1L, parallel::detectCores() - 1L)

# --- 1. Dados ----------------------------------------------------------------
secao("1. Carregar dados")
camada <- readRDS(here("data", "processed", "camada_profvar.rds"))
perfil <- readRDS(here("data", "processed", "perfil_sobrevivencia.rds"))
meta   <- readRDS(here("data", "processed", "meta_preditores.rds"))
stopifnot(!is.null(meta$cumulativas))                          # confere se o 02_preprocess.R gerou os metadados das cumulativas
cum100 <- meta$cumulativas[["100"]]
stopifnot(all(cum100 %in% names(camada)))
for (v in COVS_FATOR) {                                        # usa os mesmos níveis dos fatores no ajuste e na predição
  lv <- union(levels(as.factor(camada[[v]])), levels(as.factor(perfil[[v]])))
  camada[, (v) := factor(get(v), levels = lv)]; perfil[, (v) := factor(get(v), levels = lv)]
}
kv("Camadas (treino)", nrow(camada)); kv("Perfis (predicao)", nrow(perfil))
kv("Dobras", uniqueN(perfil$fold)); kv("Nucleos (N_CORES)", N_CORES)

# --- 2. Fórmulas -------------------------------------------------------------
secao("2. Formulas GAM")
montar_formula <- function(suaves) {
  n_uni <- vapply(suaves, function(v) length(unique(camada[[v]][!is.na(camada[[v]])])), integer(1))
  ok  <- suaves[n_uni >= 10]; lin <- suaves[n_uni < 10]     # covariáveis com menos de 10 valores distintos entram como termo linear
  paste0("soc_stock_gm2_cum_qmap ~ s(profund_inf, k = ", K_DEPTH, ") + ",
         "s(coord_x_utm, coord_y_utm, k = ", K_SPACE, ") + ",
         paste(sprintf("s(%s)", ok), collapse = " + "),
         if (length(lin)) paste0(" + ", paste(lin, collapse = " + ")) else "",
         " + ", paste(COVS_FATOR, collapse = " + "))
}
formulas <- list(base = montar_formula(COVS_SUAVE), ampliado = montar_formula(c(COVS_SUAVE, cum100)))
for (cj in CONJUNTOS) cat(sprintf("  [%s]\n  %s\n\n", cj, formulas[[cj]]))

# --- 3. Funções (executadas em processo separado) ---------------------------
ajustar_gam <- function(tr, extra) {
  suppressPackageStartupMessages(library(mgcv))                # carrega o mgcv, que interpreta os termos s()
  mgcv::bam(stats::as.formula(extra$formula, env = globalenv()), data = tr$x,
            family = stats::gaussian(), discrete = TRUE, nthreads = extra$nucleos)
}
prever_gam <- function(mod, te, extra) {
  suppressPackageStartupMessages(library(mgcv))
  out <- lapply(extra$limites, function(L) {
    nd <- te$x; nd$profund_inf <- L
    pmax(as.numeric(predict(mod, newdata = nd, type = "response")), 0)   # estoque previsto limitado a valores >= 0
  })
  names(out) <- as.character(extra$limites); out
}

# --- 4. Laço: conjunto × dobra (um modelo prevê os dois limites) ------------
resultados <- list(); predicoes <- list(); eficiencia <- list()
t_inicio <- Sys.time()
cols_cam <- unique(c("soc_stock_gm2_cum_qmap", "profund_inf", "coord_x_utm", "coord_y_utm",
                     COVS_SUAVE, cum100, COVS_FATOR))
for (cj in CONJUNTOS) {
  secao(sprintf("GAM — conjunto '%s'", cj))
  pred <- list(`30` = rep(NA_real_, nrow(perfil)), `100` = rep(NA_real_, nrow(perfil)))
  efs <- list()
  for (f in sort(unique(perfil$fold))) {
    te <- which(perfil$fold == f)
    r <- rodar_medido(ajustar_gam, prever_gam,
                      tr = list(x = as.data.frame(camada[fold != f, ..cols_cam])),
                      te = list(x = as.data.frame(perfil[te, setdiff(cols_cam, c("soc_stock_gm2_cum_qmap", "profund_inf")),
                                                         with = FALSE])),
                      extra = list(formula = formulas[[cj]], nucleos = N_CORES, limites = LIMITES),
                      isolar = ISOLAR)
    for (L in LIMITES) pred[[as.character(L)]][te] <- r$pred[[as.character(L)]]
    efs[[f]] <- cbind(data.table(modelo = "GAM", conjunto = cj, limite = "30+100", escala = "bruta"),
                      fold = f, n_treino = camada[fold != f, .N], r$eficiencia)
    cat(sprintf("  dobra %2d: %d camadas no treino | ajuste %.1f s | memoria %.0f MB\n",
                f, camada[fold != f, .N], r$eficiencia$tempo_ajuste_s, r$eficiencia$mem_pico_mb))
  }
  eficiencia[[cj]] <- rbindlist(efs)

  for (L in LIMITES) {
    alvo   <- perfil[[paste0("alvo_", L)]]
    evento <- as.integer(perfil$tempo_espessura >= L | perfil$evento_rock == 1)
    p      <- pred[[as.character(L)]]
    ok <- is.finite(alvo); uc <- ok & evento == 1; ce <- ok & evento == 0
    rot <- data.table(modelo = "GAM", conjunto = cj, limite = L, escala = "bruta")
    res <- data.table(rot, avaliacao = "completos", metricas_resumo(alvo[uc], p[uc]),
                      viol_lim_inf_pct = 100 * mean(p[ce] < alvo[ce]))
    print(res[, .(limite, n, rmse = round(rmse), mae = round(mae), ccc = round(ccc, 3),
                  vies = round(vies), viol_lim_inf_pct = round(viol_lim_inf_pct, 1))])
    resultados[[length(resultados) + 1]] <- res
    predicoes[[length(predicoes) + 1]] <- data.table(
      rot, id = perfil$id[ok], fold = perfil$fold[ok], evento = evento[ok],
      obs = alvo[ok], pred = p[ok])
    g <- fig_obs_pred(alvo[uc], p[uc], cor = CORES_MODELO[["GAM"]])
    salvar_figura(g, sprintf("06_gam_obs_vs_pred_%dcm_%s.png", L, cj),
                  largura_cm = 8, altura_cm = 8, pasta = dir_fig)
  }
}

# --- 5. Consolidação e gravação ----------------------------------------------
secao("Resultados consolidados (GAM, perfis completos)")
tab <- rbindlist(resultados)
print(tab[, .(conjunto, limite, n, rmse = round(rmse), mae = round(mae), ccc = round(ccc, 3),
              vies = round(vies), r2 = round(r2, 3), viol_lim_inf_pct = round(viol_lim_inf_pct, 1))])
fwrite(tab, file.path(dir_tab, "06_gam.csv"))
fwrite(rbindlist(predicoes), file.path(dir_tab, "06_gam_pred.csv"))

secao("Eficiencia computacional (media entre dobras; um ajuste serve aos dois limites)")
ef_dobras <- rbindlist(eficiencia)
ef <- resumir_eficiencia(copy(ef_dobras), por = c("modelo", "conjunto", "limite", "escala"))
print(ef[, .(conjunto, tempo_ajuste_s, tempo_predicao_s, cpu_ajuste_s, razao_cpu, mem_pico_mb)])
fwrite(ef_dobras, file.path(dir_tab, "06_eficiencia_dobras.csv"))
fwrite(ef, file.path(dir_tab, "06_eficiencia.csv"))
kv("Tempo total do script", sprintf("%.1f min", as.numeric(difftime(Sys.time(), t_inicio, units = "mins"))))
finalizar_log()
