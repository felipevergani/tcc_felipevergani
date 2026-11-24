# =============================================================================
# R/cumulativas.R  —  Covariáveis cumulativas do SoilGrids até o limite L
# Autor: Felipe Brun Vergani (2026)
# =============================================================================
# Soma, camada a camada do SoilGrids até a profundidade L, cinco quantidades
# análogas ao estoque de COS. Usado pelo 02_preprocess.R e pelo
# 03b_sensibilidade.R, sempre depois da imputação dos 30 SoilGrids.
#
# Unidades de origem (SoilGrids 2.0): soc dg/kg, bdod cg/cm³, cfvo cm³/dm³,
# clay e sand g/kg. Para cada camada k, de espessura e_k (cm):
#   terra fina (kg/m²)     = bdod/100 * (1 - cfvo/1000) * e_k * 10
#   estoque de COS (g/m²)  = soc/10 (g/kg) * terra fina (kg/m²)
#   argila e areia (kg/m²) = clay ou sand/1000 * terra fina
#   fragmentos (L/m²)      = cfvo/1000 * e_k * 10
# =============================================================================

# Camadas do SoilGrids: sufixo do nome, espessura (cm) e profundidade inferior (cm)
CAMADAS_SG <- data.frame(k    = c("00_05", "05_15", "15_30", "30_60", "60_100"),
                         esp  = c(5, 10, 15, 30, 40),
                         base = c(5, 15, 30, 60, 100))

# Acrescenta as colunas sg_*_L em 'd' (data.table, por referência) e devolve os
# nomes criados por limite: list(`30` = c(...), `100` = c(...))
calc_cumulativas <- function(d, limites = c(30, 100)) {
  nomes <- list()
  for (L in limites) {
    ks <- CAMADAS_SG[CAMADAS_SG$base <= L, ]
    col <- function(v, k) d[[paste0(v, "_", k, "cm")]]
    tf  <- function(k, e) col("bdod", k) / 100 * (1 - col("cfvo", k) / 1000) * e * 10
    soma <- function(f) Reduce(`+`, Map(f, ks$k, ks$esp))
    nm <- paste0(c("sg_soc_stock_", "sg_terrafina_", "sg_argila_", "sg_areia_", "sg_cfvo_"), L)
    d[, (nm[1]) := soma(function(k, e) col("soc",  k) / 10   * tf(k, e))]
    d[, (nm[2]) := soma(function(k, e) tf(k, e))]
    d[, (nm[3]) := soma(function(k, e) col("clay", k) / 1000 * tf(k, e))]
    d[, (nm[4]) := soma(function(k, e) col("sand", k) / 1000 * tf(k, e))]
    d[, (nm[5]) := soma(function(k, e) col("cfvo", k) / 1000 * e * 10)]
    nomes[[as.character(L)]] <- nm
  }
  nomes
}
