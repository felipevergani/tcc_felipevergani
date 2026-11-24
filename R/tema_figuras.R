# =============================================================================
# R/tema_figuras.R  —  Padrão visual das figuras do TCC
# Autor: Felipe Brun Vergani (2026)
# =============================================================================
# Pacotes:
#   ggplot2   gráficos
#   ragg      gravação do PNG (texto e linhas mais nítidos que o png() padrão,
#             com as fontes do sistema, como Arial)
#   scales    números no formato brasileiro (1.234,5)
#   patchwork figuras com painéis (a), (b), ...
#
# O título de cada figura fica na legenda do documento ("Figura N - ..."), e não
# dentro da imagem; por isso salvar_figura() remove o título do gráfico. A
# largura padrão é de 16 cm (área útil da página A4 com margens de 3 e 2 cm), em
# PNG a 300 dpi. As cores seguem a paleta Okabe-Ito (adequada a daltônicos) e
# são fixas por modelo, por grupo de bioma e por situação do perfil, de modo que
# a mesma cor tenha o mesmo significado em todas as figuras.
# =============================================================================

for (p in c("ggplot2", "ragg", "scales", "patchwork"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)

FONTE_FIG   <- if (.Platform$OS.type == "windows") "Arial" else "sans"
LARGURA_CM  <- 16
DPI_FIG     <- 300

CORES_MODELO <- c("RF" = "#666666", "RSF" = "#0072B2", "IPC-RF" = "#D55E00",
                  "GAM" = "#009E73", "RF casos completos" = "#CC79A7")
CORES_BIOMA  <- c("Amazônia" = "#009E73", "Caatinga" = "#E69F00",
                  "Cerrado + Pantanal" = "#CC79A7", "Mata Atlântica + Pampa" = "#0072B2")
CORES_STATUS <- c("Completos" = "#0072B2", "Censurados" = "#D55E00")

# nomes dos grupos de bioma com acento (o código usa a versão sem acento)
rotulo_bioma <- function(x) {
  x <- as.character(x)
  x[x == "Amazonia"] <- "Amazônia"
  x[x == "Mata Atlantica + Pampa"] <- "Mata Atlântica + Pampa"
  x
}

# formato brasileiro: milhar com ponto e decimal com virgula
num_br <- function(...) scales::label_number(big.mark = ".", decimal.mark = ",", ...)
pct_br <- function(...) scales::label_percent(big.mark = ".", decimal.mark = ",", ...)

# tema base: fundo branco, grade discreta, legenda embaixo, texto preto
theme_tcc <- function(base_size = 10) {
  ggplot2::theme_minimal(base_size = base_size, base_family = FONTE_FIG) +
    ggplot2::theme(
      text              = ggplot2::element_text(colour = "black"),
      axis.text         = ggplot2::element_text(colour = "black", size = base_size - 1),
      axis.title        = ggplot2::element_text(size = base_size),
      axis.line         = ggplot2::element_line(colour = "black", linewidth = 0.3),
      axis.ticks        = ggplot2::element_line(colour = "black", linewidth = 0.3),
      panel.grid.major  = ggplot2::element_line(colour = "grey88", linewidth = 0.3),
      panel.grid.minor  = ggplot2::element_blank(),
      legend.position   = "bottom",
      legend.title      = ggplot2::element_text(size = base_size - 1),
      legend.text       = ggplot2::element_text(size = base_size - 1),
      legend.key.size   = ggplot2::unit(0.4, "cm"),
      strip.text        = ggplot2::element_text(face = "bold", size = base_size),
      plot.tag          = ggplot2::element_text(face = "bold", size = base_size),
      plot.margin       = ggplot2::margin(4, 6, 4, 4))
}

# salva em outputs/figuras/ como PNG 300 dpi (ragg), sem título interno
#   largura_cm: 16 (página inteira) ou 8 (meia coluna); altura em cm
salvar_figura <- function(g, nome, largura_cm = LARGURA_CM, altura_cm = 10,
                          manter_titulo = FALSE, pasta = here::here("outputs", "figuras")) {
  dir.create(pasta, showWarnings = FALSE, recursive = TRUE)
  if (!manter_titulo && inherits(g, "ggplot")) g <- g + ggplot2::labs(title = NULL, subtitle = NULL)
  fp <- file.path(pasta, nome)
  ggplot2::ggsave(fp, g, device = ragg::agg_png, width = largura_cm, height = altura_cm,
                  units = "cm", dpi = DPI_FIG, bg = "white")
  cat(sprintf("  [figura salva] %s\n", fp))
  invisible(fp)
}

# gráfico observado × predito padrão (perfis completos)
# Eixos em escala logaritmica: o estoque vai de centenas a >100.000 g/m2 e, em
# escala linear, os poucos valores extremos comprimem a nuvem de pontos perto de
# zero. Valores <= 0 ficam de fora do gráfico (não das métricas).
fig_obs_pred <- function(obs, pred, cor = "#0072B2", log = TRUE) {
  d <- data.frame(obs = obs, pred = pred)
  if (log) d <- d[is.finite(d$obs) & is.finite(d$pred) & d$obs > 0 & d$pred > 0, ]
  lim <- range(c(d$obs, d$pred), na.rm = TRUE)
  esc <- if (log) ggplot2::scale_x_log10 else ggplot2::scale_x_continuous
  escy <- if (log) ggplot2::scale_y_log10 else ggplot2::scale_y_continuous
  ggplot2::ggplot(d, ggplot2::aes(obs, pred)) +
    ggplot2::geom_point(alpha = 0.3, size = 0.7, colour = cor, stroke = 0) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.4) +
    ggplot2::coord_equal(xlim = lim, ylim = lim) +
    esc(labels = num_br(accuracy = 1)) + escy(labels = num_br(accuracy = 1)) +
    ggplot2::labs(x = paste0("Observado (g/m²", if (log) ", escala log" else "", ")"),
                  y = paste0("Predito (g/m²", if (log) ", escala log" else "", ")")) +
    theme_tcc()
}
