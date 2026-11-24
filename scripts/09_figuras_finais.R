# =============================================================================
# 09_figuras_finais.R  —  Figuras finais do texto
# Autor: Felipe Brun Vergani (2026)
# TCC: Aprendizado de Máquina na Modelagem de Dados Censurados (estoque de COS)
# -----------------------------------------------------------------------------
# Não ajusta modelos: lê as tabelas gravadas pelos scripts 01 a 08b (e o
# perfil_sobrevivencia.rds, para o mapa e o mecanismo do IPCW) e desenha as
# figuras do texto no padrão de R/tema_figuras.R (16 cm, 300 dpi, paleta
# Okabe-Ito, cores fixas por modelo, números no formato brasileiro e sem título
# dentro da imagem). Cada figura é gerada em um bloco protegido: se uma falhar,
# o erro é registrado no log e as demais continuam.
# Em relação às figuras dos scripts anteriores:
#   - mapa do 01: inclui os limites dos biomas do IBGE (geobr);
#   - 06b: rótulos completos e configurações instáveis marcadas (escala log e Tweedie);
#   - biomas do 07: rótulos dos modelos sem sobreposição e legenda de cor legível;
#   - eficiência do 07: painéis separados de tempo e de memória;
#   - calibração do 08b: rótulos de 90% e 95% sem sobreposição no eixo x;
#   - intervalos por perfil do 08b: o eixo y não é esticado pelos perfis com
#     estoque quase zero (< 100 g/m², que ficam fora do desenho).
# Figuras adicionais: conceito de censura, mecanismo do IPCW, observado × predito
# dos 5 modelos, comparação pareada por dobra, efeito das covariáveis
# cumulativas e sensibilidade conjunta (RF, RSF e GAM).
# Entradas: outputs/tabelas/{01,03b,04b,06b,07,08,08b}_*.csv, *_pred.csv
#           data/processed/perfil_sobrevivencia.rds
#           data/raw/biomas_ibge2019.gpkg (obtido pelo geobr se não existir)
# Saídas:   outputs/figuras_finais/fig_<seção>_<nome>.png
#           outputs/tabelas/09_indice_figuras.csv  (arquivo, seção e legenda)
#           outputs/logs/09_figuras_finais.log
# =============================================================================

# --- 0. Preparação -----------------------------------------------------------
pacotes <- c("here", "data.table", "ggplot2", "patchwork", "scales", "survival")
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
here::i_am("scripts/09_figuras_finais.R")
library(here); library(data.table); library(ggplot2); library(patchwork); library(survival)
source(here("R", "tema_figuras.R"))
source(here("R", "log.R"))
iniciar_log("09_figuras_finais")   # copia a saída do Console em outputs/logs/

dir_tab <- here("outputs", "tabelas")
dir_ff  <- here("outputs", "figuras_finais")
dir.create(dir_ff, showWarnings = FALSE, recursive = TRUE)
.linha <- function(ch = "=", n = 78) cat(strrep(ch, n), "\n", sep = "")
secao  <- function(txt) { cat("\n"); .linha("="); cat("  ", toupper(txt), "\n", sep = ""); .linha("=") }
kv     <- function(k, v) cat(sprintf("  %-46s %s\n", paste0(k, ":"), v))

# --- Configuração e funções auxiliares --------------------------------------
MODELOS   <- c("RF", "RF casos completos", "IPC-RF", "RSF", "GAM")
CORES_LIM <- c("0–30 cm" = "#56B4E9", "0–100 cm" = "#0072B2",
               "30 e 100 cm (um ajuste)" = "#E69F00")
rot_lim    <- function(L) factor(sprintf("0–%s cm", L), levels = c("0–30 cm", "0–100 cm"))
quebra_mod <- function(x) sub("RF casos completos", "RF casos\ncompletos", x, fixed = TRUE)
grupo_bioma <- function(b) {                      # igual ao 01, ao 07 e ao 08b
  b <- as.character(b)
  fifelse(grepl("Amaz", b, useBytes = TRUE), "Amazônia",
  fifelse(grepl("Cerrado|Pantanal", b, useBytes = TRUE), "Cerrado + Pantanal",
  fifelse(grepl("Mata Atl|Pampa", b, useBytes = TRUE), "Mata Atlântica + Pampa",
  fifelse(grepl("Caatinga", b, useBytes = TRUE), "Caatinga", NA_character_))))
}
ler <- function(arq) {
  f <- file.path(dir_tab, arq)
  if (!file.exists(f)) stop("falta a tabela ", arq, " (rode o script que a gera)")
  fread(f, encoding = "UTF-8")
}

# Registro das figuras (gravado em 09_indice_figuras.csv)
indice <- list()
fig <- function(g, nome, secao_txt, legenda, altura_cm, largura_cm = LARGURA_CM) {
  salvar_figura(g, nome, largura_cm = largura_cm, altura_cm = altura_cm, pasta = dir_ff)
  indice[[length(indice) + 1]] <<- data.table(arquivo = nome, secao = secao_txt, legenda_sugerida = legenda)
}
# Bloco protegido: uma figura com erro não interrompe as demais
falhas <- character(0)
bloco <- function(nome, expr) {
  cat(sprintf("\n  -> %s\n", nome))
  tryCatch(expr, error = function(e) {
    cat("     ERRO:", conditionMessage(e), "\n")
    falhas <<- c(falhas, nome)
  })
  invisible(NULL)
}

secao("1. Dados")
perfil <- readRDS(here("data", "processed", "perfil_sobrevivencia.rds"))
kv("Perfis", nrow(perfil))
bench <- ler("07_benchmark.csv")
bench[, modelo := factor(modelo, levels = MODELOS)]
kv("Linhas do 07_benchmark", nrow(bench))

# =============================================================================
secao("2. Metodos (capitulos 2 e 3)")
# =============================================================================

bloco("Conceito de censura a direita", {
  pr <- data.table(perfil = paste0("P", 1:5), fundo = c(20, 45, 80, 60, 130),
                   rocha = c(FALSE, FALSE, FALSE, TRUE, FALSE))
  niv <- c("Completo nos dois limites", "Completo em 0–30 cm, censurado em 0–100 cm",
           "Censurado nos dois limites")
  pr[, x := .I]
  pr[, situacao := factor(fifelse(rocha | fundo >= 100, niv[1],
                          fifelse(fundo >= 30, niv[2], niv[3])), levels = niv)]
  pr[, rotulo := paste0(fundo, " cm")]
  g <- ggplot(pr) +
    geom_rect(aes(xmin = x - 0.3, xmax = x + 0.3, ymin = 0, ymax = fundo, fill = situacao)) +
    geom_rect(data = pr[rocha == TRUE], aes(xmin = x - 0.3, xmax = x + 0.3, ymin = fundo, ymax = fundo + 16),
              fill = "grey35") +
    geom_text(data = pr[rocha == TRUE], aes(x, fundo + 8), label = "rocha", colour = "white",
              size = 2.6, family = FONTE_FIG) +
    geom_text(aes(x, fundo + fifelse(rocha, 22, 6), label = rotulo), size = 2.6, family = FONTE_FIG) +
    geom_hline(yintercept = c(30, 100), linetype = 2, linewidth = 0.3) +
    annotate("text", x = 0.55, y = c(30, 100), label = c("limite de 30 cm", "limite de 100 cm"),
             vjust = 1.6, hjust = 0, size = 2.6, family = FONTE_FIG) +
    scale_y_reverse(limits = c(150, 0), breaks = c(0, 30, 60, 100, 130)) +
    scale_x_continuous(breaks = pr$x, labels = pr$perfil) +
    scale_fill_manual(values = setNames(c("#0072B2", "#E69F00", "#D55E00"), niv)) +
    guides(fill = guide_legend(nrow = 3)) +
    labs(x = "Perfis de exemplo", y = "Profundidade amostrada (cm)", fill = NULL) +
    theme_tcc() + theme(panel.grid.major.x = element_blank())
  fig(g, "fig_2-6_conceito_censura.png", "2.6.2 / 3.2.2",
      "Exemplos de perfis completos e censurados à direita nos limites de 0–30 e 0–100 cm", 10)
})

bloco("Mapa dos perfis com os limites dos biomas", {
  arq <- here("data", "raw", "biomas_ibge2019.gpkg")
  biomas_sf <- tryCatch({
    if (!requireNamespace("sf", quietly = TRUE)) install.packages("sf")
    if (!file.exists(arq)) {
      if (!requireNamespace("geobr", quietly = TRUE)) install.packages("geobr")
      options(timeout = max(600, getOption("timeout")))
      b <- geobr::read_biomes(year = 2019, simplified = TRUE, showProgress = FALSE)
      if (!inherits(b, "sf")) stop("download do geobr falhou (arquivo vazio ou corrompido)")
      b <- b[!grepl("Sistema Costeiro", b$name_biome), ]
      sf::st_write(b, arq, quiet = TRUE)
      cat("     limites dos biomas salvos em data/raw/biomas_ibge2019.gpkg\n")
    }
    b <- sf::st_read(arq, quiet = TRUE)
    b[!grepl("Sistema Costeiro", b$name_biome), ]
  }, error = function(e) {
    cat("     (aviso: limites dos biomas nao carregados -", conditionMessage(e), ")\n"); NULL })
  pts <- perfil[!is.na(coord_x) & !is.na(coord_y), .(coord_x, coord_y, grupo = grupo_bioma(bioma))]
  pts[, grupo := factor(grupo, levels = names(CORES_BIOMA))]
  g <- ggplot()
  if (!is.null(biomas_sf))
    g <- g + geom_sf(data = biomas_sf, fill = "grey97", colour = "grey40", linewidth = 0.3)
  g <- g +
    geom_point(data = pts, aes(coord_x, coord_y, colour = grupo), size = 0.35, alpha = 0.6) +
    scale_colour_manual(values = CORES_BIOMA, na.value = "grey60") +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1), nrow = 2)) +
    labs(x = "Longitude", y = "Latitude", colour = NULL) +
    theme_tcc() + theme(axis.line = element_blank()) +
    (if (!is.null(biomas_sf)) coord_sf(xlim = c(-74.5, -34), ylim = c(-34, 5.6), expand = FALSE)
     else coord_quickmap())   # recorte que exclui as ilhas oceânicas (Trindade), que esticavam o eixo
  kv("     Limites dos biomas no mapa", if (is.null(biomas_sf)) "NAO (so os pontos)" else "sim")
  fig(g, "fig_3-2_mapa_perfis.png", "3.2.1 / 3.9",
      sprintf("Localização dos %s perfis de solo utilizados, por grupo de bioma (limites: IBGE, 2019)",
              format(nrow(pts), big.mark = ".")), 15)
})

bloco("Censura por grupo de bioma", {
  cb <- ler("01_censura_por_bioma.csv")
  cb[, `:=`(grupo = factor(rotulo_bioma(grupo), levels = names(CORES_BIOMA)),
            lim = factor(fifelse(grepl("100", limite), "0–100 cm", "0–30 cm"), levels = c("0–30 cm", "0–100 cm")))]
  g <- ggplot(cb, aes(grupo, censura_pct, fill = lim)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7) +
    geom_text(aes(label = paste0(num_br(accuracy = 0.1)(censura_pct), " %")),
              position = position_dodge(width = 0.75), vjust = -0.4, size = 2.6, family = FONTE_FIG) +
    scale_fill_manual(values = CORES_LIM[1:2]) +
    scale_y_continuous(labels = function(x) paste0(x, " %"), limits = c(0, 100),
                       expand = expansion(mult = c(0, 0.02))) +
    scale_x_discrete(labels = function(x) sub(" + ", " +\n", x, fixed = TRUE)) +
    labs(x = NULL, y = "Perfis censurados", fill = NULL) + theme_tcc()
  fig(g, "fig_4-1_censura_biomas.png", "4.1",
      "Proporção de perfis censurados à direita por grupo de bioma e limite de profundidade", 8)
})

bloco("Mecanismo do IPCW (curva da censura e pesos)", {
  mec <- rbindlist(lapply(c(30, 100), function(L) {
    alvo <- perfil[[paste0("alvo_", L)]]
    ok   <- is.finite(alvo)
    tempo <- alvo[ok]
    ev    <- as.integer(perfil$tempo_espessura[ok] >= L | perfil$evento_rock[ok] == 1)
    km   <- survfit(Surv(tempo, 1 - ev) ~ 1)
    comp <- ev == 1
    idx  <- findInterval(tempo[comp], km$time, left.open = TRUE)
    g_   <- ifelse(idx == 0, 1, km$surv[pmax(idx, 1)])
    w    <- 1 / pmax(g_, 0.05); w <- pmin(w, quantile(w, 0.99))      # igual ao 05
    d <- data.table(lim = rot_lim(L), estoque = tempo[comp], G = g_, w = w)
    d[estoque <= quantile(estoque, 0.99)][order(estoque)]
  }))
  ga <- ggplot(mec, aes(estoque, G, colour = lim)) + geom_step(linewidth = 0.6) +
    scale_colour_manual(values = CORES_LIM[1:2]) +
    scale_x_continuous(labels = num_br()) + scale_y_continuous(labels = pct_br(), limits = c(0, 1)) +
    labs(x = "Estoque de COS observado (g/m²)", y = "Probabilidade de não\nser censurado, Ĝ", colour = NULL) +
    theme_tcc()
  gb <- ggplot(mec, aes(estoque, w, colour = lim)) + geom_step(linewidth = 0.6) +
    scale_colour_manual(values = CORES_LIM[1:2]) +
    scale_x_continuous(labels = num_br()) + scale_y_continuous(labels = num_br(accuracy = 0.1)) +
    labs(x = "Estoque de COS observado (g/m²)", y = "Peso IPCW do\nperfil completo", colour = NULL) +
    theme_tcc()
  g <- (ga / gb) + plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") & theme(legend.position = "bottom")
  fig(g, "fig_3-3_mecanismo_ipcw.png", "3.3.2",
      "Curva de Kaplan-Meier da censura (a) e pesos IPCW dos perfis completos (b), estimados com todos os perfis (ilustração; no ajuste, a estimação é feita dentro de cada dobra)", 13)
})

# =============================================================================
secao("3. Resultados nos dados reais (4.2, 4.3, 4.5)")
# =============================================================================

bloco("Metricas dos cinco modelos", {
  m <- bench[conjunto == "ampliado", .(modelo, limite, rmse, ccc, vies, viol_lim_inf_pct)]
  rot_met <- c(rmse = "RMSE (g/m²)", ccc = "CCC", vies = "Viés (g/m²)",
               viol_lim_inf_pct = "Censurados abaixo do\nvalor observado (%)")
  ml <- melt(m, id.vars = c("modelo", "limite"), variable.name = "metrica", value.name = "valor")
  ml[, metrica := as.character(metrica)]
  ml[, painel := factor(paste0(sprintf("0–%d cm", limite), "\n", rot_met[metrica]),
                        levels = as.vector(outer(c("0–30 cm", "0–100 cm"), rot_met, paste, sep = "\n")))]
  ml[, modelo := factor(modelo, levels = rev(MODELOS))]
  g <- ggplot(ml, aes(valor, modelo, colour = modelo)) +
    geom_vline(data = ml[metrica == "vies"], aes(xintercept = 0), linewidth = 0.3, linetype = 2) +
    geom_segment(aes(x = 0, xend = valor, yend = modelo),
                 linewidth = 0.5, alpha = 0.6) +
    geom_point(size = 2) +
    facet_wrap(~ painel, scales = "free_x", nrow = 2, dir = "v") +
    scale_colour_manual(values = CORES_MODELO, guide = "none") +
    scale_y_discrete(labels = quebra_mod) +
    scale_x_continuous(labels = num_br(), n.breaks = 3, expand = expansion(mult = c(0.05, 0.12))) +
    labs(x = NULL, y = NULL) + theme_tcc(base_size = 9) +
    theme(strip.text = element_text(size = 8), panel.spacing.x = unit(0.7, "cm"))
  fig(g, "fig_4-2_metricas_modelos.png", "4.2",
      "RMSE, CCC, viés e proporção de perfis censurados com predição abaixo do valor observado, por modelo e limite (validação cruzada espacial, conjunto ampliado)", 12)
})

bloco("Observado x predito dos cinco modelos", {
  arqs <- c("03_baseline_rf_pred.csv", "05_ipc_rf_pred.csv", "04_rsf_pred.csv", "06_gam_pred.csv")
  cols <- c("modelo", "conjunto", "limite", "escala", "evento", "obs", "pred")
  op <- rbindlist(lapply(arqs, function(a) ler(a)[, ..cols]))
  op <- op[conjunto == "ampliado" & escala == "bruta" & evento == 1 & obs > 0 & pred > 0]
  op[, `:=`(modelo = factor(modelo, levels = MODELOS), lim = rot_lim(limite))]
  # Faixa comum por limite (0,1% a 99,9% do observado e do predito, mínimo de 100 g/m²):
  # todos os painéis de uma coluna ficam quadrados e iguais, com a linha 1:1 na diagonal
  rng <- op[, .(lo = max(100, quantile(c(obs, pred), 0.001)), hi = quantile(c(obs, pred), 0.999)), by = lim]
  op  <- merge(op, rng, by = "lim")[obs >= lo & obs <= hi & pred >= lo & pred <= hi]
  kv("     Pontos desenhados", nrow(op))
  caixa <- merge(CJ(modelo = factor(MODELOS, levels = MODELOS), lim = rng$lim),
                 rng, by = "lim")[, .(obs = c(lo, hi), pred = c(lo, hi)), by = .(modelo, lim)]
  ann <- merge(bench[conjunto == "ampliado", .(modelo, lim = rot_lim(limite),
               rot = paste0("CCC = ", num_br(accuracy = 0.001)(ccc)))], rng, by = "lim")
  ann[, `:=`(xmin = lo, ymax = hi)]
  g <- ggplot(op, aes(obs, pred, colour = modelo)) +
    geom_blank(data = caixa) +
    geom_point(size = 0.3, alpha = 0.15, stroke = 0) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.3) +
    geom_text(data = ann, aes(xmin, ymax, label = rot), inherit.aes = FALSE, hjust = 0, vjust = 1,
              size = 2.5, family = FONTE_FIG) +
    facet_grid(modelo ~ lim, scales = "free", labeller = labeller(modelo = quebra_mod)) +
    scale_x_log10(labels = num_br(accuracy = 1)) + scale_y_log10(labels = num_br(accuracy = 1)) +
    scale_colour_manual(values = CORES_MODELO, guide = "none") +
    labs(x = "Estoque observado (g/m², escala log)", y = "Estoque predito (g/m², escala log)") +
    theme_tcc(base_size = 9)
  fig(g, "fig_4-2_obs_pred_modelos.png", "4.2",
      "Estoque de COS observado e predito nos perfis completos, por modelo e limite (escala logarítmica; a linha tracejada indica a predição perfeita)", 22)
})

bloco("Comparacao pareada por dobra", {
  pw <- ler("07_pareado_dobras.csv")[conjunto == "ampliado"]
  par <- rbind(
    pw[, .(limite, linha = modelo_a, coluna = modelo_b, ccc = a_maior_ccc, rmse = a_menor_rmse)],
    pw[, .(limite, linha = modelo_b, coluna = modelo_a, ccc = dobras - a_maior_ccc, rmse = dobras - a_menor_rmse)])
  niv <- c("8 a 10 dobras (vence de forma consistente)", "3 a 7 dobras", "0 a 2 dobras (perde de forma consistente)")
  cores <- setNames(c("#0072B2", "grey90", "#E69F00"), niv)
  mapa <- function(v, xlab) {
    d <- copy(par)[, `:=`(n = get(v), lim = rot_lim(limite))]
    d[, classe := factor(fifelse(n >= 8, niv[1], fifelse(n <= 2, niv[3], niv[2])), levels = niv)]
    ggplot(d, aes(coluna, linha, fill = classe)) +
      geom_tile(colour = "white", linewidth = 0.6) +
      geom_text(aes(label = n, colour = n >= 8), size = 2.8, family = FONTE_FIG) +
      facet_wrap(~ lim) +
      scale_fill_manual(values = cores, drop = FALSE) +
      scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
      scale_x_discrete(limits = MODELOS, labels = quebra_mod) +
      scale_y_discrete(limits = rev(MODELOS), labels = quebra_mod) +
      labs(x = xlab, y = "Modelo", fill = NULL) + theme_tcc(base_size = 9) +
      theme(panel.grid = element_blank(), axis.line = element_blank(), axis.ticks = element_blank())
  }
  g <- (mapa("ccc", "Adversário — dobras em que o modelo da linha teve CCC maior") /
        mapa("rmse", "Adversário — dobras em que o modelo da linha teve RMSE menor")) +
    plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
    theme(legend.position = "bottom") & guides(fill = guide_legend(nrow = 2))
  fig(g, "fig_4-2_comparacao_pareada.png", "4.2",
      "Número de dobras da validação cruzada espacial (de 10) em que o modelo da linha superou o adversário em CCC (a) e em RMSE (b)", 19)
})

bloco("CCC por grupo de bioma", {
  b <- ler("07_biomas.csv")[conjunto == "ampliado"]
  b[, `:=`(lim = rot_lim(limite), modelo = factor(modelo, levels = MODELOS),
           grupo = factor(rotulo_bioma(grupo), levels = rev(names(CORES_BIOMA))))]
  g <- ggplot(b, aes(modelo, grupo, fill = ccc)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = num_br(accuracy = 0.01)(ccc), colour = ccc > 0.3), size = 2.7, family = FONTE_FIG) +
    facet_wrap(~ lim) +
    scale_fill_gradient(low = "white", high = "#0072B2", limits = c(min(0, min(b$ccc)), max(b$ccc)),
                        labels = num_br(accuracy = 0.1)) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
    scale_x_discrete(labels = quebra_mod) +
    scale_y_discrete(labels = function(x) sub(" + ", " +\n", x, fixed = TRUE)) +
    guides(fill = guide_colourbar(barwidth = unit(6, "cm"), barheight = unit(0.3, "cm"),
                                  title.vjust = 0.9)) +
    labs(x = NULL, y = NULL, fill = "CCC") + theme_tcc(base_size = 9) +
    theme(panel.grid = element_blank(), axis.line = element_blank(), axis.ticks = element_blank())
  fig(g, "fig_4-2_biomas_ccc.png", "3.9 / 4.2",
      "CCC de cada modelo por grupo de bioma e limite de profundidade (validação cruzada espacial)", 9)
})

bloco("Efeito das covariaveis cumulativas (base x ampliado)", {
  d <- melt(bench[, .(conjunto, limite, modelo = as.character(modelo), rmse, ccc)],
            id.vars = c("conjunto", "limite", "modelo"), variable.name = "metrica", value.name = "valor")
  d[, painel := factor(paste0(fifelse(metrica == "ccc", "CCC", "RMSE (g/m²)"), " — ", sprintf("0–%d cm", limite)),
                       levels = c("CCC — 0–30 cm", "CCC — 0–100 cm", "RMSE (g/m²) — 0–30 cm", "RMSE (g/m²) — 0–100 cm"))]
  w <- dcast(d, painel + modelo ~ conjunto, value.var = "valor")
  d[, `:=`(modelo = factor(modelo, levels = rev(MODELOS)),
           conjunto = factor(conjunto, levels = c("base", "ampliado"),
                             labels = c("Conjunto base (54 covariáveis)",
                                        "Conjunto ampliado (+ SoilGrids e cumulativas)")))]
  w[, modelo := factor(modelo, levels = rev(MODELOS))]
  g <- ggplot() +
    geom_segment(data = w, aes(x = base, xend = ampliado, y = modelo, yend = modelo), colour = "grey60",
                 linewidth = 0.5) +
    geom_point(data = d, aes(valor, modelo, colour = modelo, shape = conjunto), size = 2, stroke = 0.7) +
    facet_wrap(~ painel, scales = "free_x", ncol = 2) +
    scale_shape_manual(values = c(1, 16)) +
    scale_colour_manual(values = CORES_MODELO, guide = "none") +
    scale_y_discrete(labels = quebra_mod) + scale_x_continuous(labels = num_br(), n.breaks = 4) +
    guides(shape = guide_legend(nrow = 2)) +
    labs(x = NULL, y = NULL, shape = NULL) + theme_tcc(base_size = 9)
  fig(g, "fig_4-3_covariaveis_cumulativas.png", "4.3",
      "CCC e RMSE de cada modelo com o conjunto base e com o conjunto ampliado de covariáveis (SoilGrids e covariáveis cumulativas)", 12)
})

bloco("Eficiencia computacional", {
  ef <- ler("07_eficiencia.csv")[conjunto == "ampliado"]
  ef[, lim := factor(fifelse(as.character(limite) == "30", "0–30 cm",
                     fifelse(as.character(limite) == "100", "0–100 cm", "30 e 100 cm (um ajuste)")),
                     levels = names(CORES_LIM))]
  ef[, modelo := factor(modelo, levels = MODELOS)]
  pe <- function(v, dp, ylab, eixo_y = TRUE) {
    ggplot(ef, aes(modelo, get(v), colour = lim)) +
      geom_pointrange(aes(ymin = pmax(get(v) - get(dp), get(v) * 0.5), ymax = get(v) + get(dp)),
                      position = position_dodge(width = 0.6), size = 0.25, linewidth = 0.5) +
      scale_y_log10(labels = num_br(accuracy = 1)) +
      scale_x_discrete(limits = rev(MODELOS), labels = quebra_mod) +
      scale_colour_manual(values = CORES_LIM, drop = FALSE) +
      coord_flip() + labs(x = NULL, y = ylab, colour = NULL) + theme_tcc(base_size = 9) +
      (if (!eixo_y) theme(axis.text.y = element_blank()) else theme())
  }
  g <- (pe("tempo_ajuste_s", "tempo_ajuste_s_dp", "Tempo de ajuste por dobra\n(s, escala log)") |
        pe("mem_pico_mb", "mem_pico_mb_dp", "Pico de memória por ajuste\n(MB, escala log)", FALSE)) +
    plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") & theme(legend.position = "bottom")
  fig(g, "fig_4-5_eficiencia.png", "4.5",
      "Tempo de ajuste (a) e pico de memória (b) por dobra, média ± desvio-padrão entre as 10 dobras (conjunto ampliado; o GAM ajusta os dois limites de uma vez)", 9)
})

# =============================================================================
secao("4. Simulacao (4.4) e incerteza (4.6)")
# =============================================================================

sim_fig <- function(y, ylab, zero, nome, legenda) {
  s <- ler("08_simulacao.csv")[grupo == "censurados"]
  s[, `:=`(lim = rot_lim(limite), modelo = factor(modelo, levels = MODELOS),
           mec = factor(fifelse(grepl("inform", mecanismo), "Censura informativa", "Censura aleatória"),
                        levels = c("Censura aleatória", "Censura informativa")))]
  g <- ggplot(s, aes(100 * censura_alvo, get(y), colour = modelo, group = modelo)) +
    (if (zero) geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3) else NULL) +
    geom_line(aes(linewidth = modelo == "IPC-RF")) + geom_point(size = 1.5) +
    facet_grid(mec ~ lim, scales = "free_y") +
    scale_linewidth_manual(values = c(`TRUE` = 1.1, `FALSE` = 0.5), guide = "none") +
    scale_colour_manual(values = CORES_MODELO) +
    scale_x_continuous(breaks = c(20, 40, 60), labels = function(x) paste0(x, " %")) +
    scale_y_continuous(labels = num_br(accuracy = if (zero) 1 else 0.01)) +
    guides(colour = guide_legend(nrow = 2)) +
    labs(x = "Proporção de perfis censurados na simulação", y = ylab, colour = NULL) + theme_tcc(base_size = 9)
  fig(g, nome, "4.4", legenda, 12)
}
bloco("Simulacao: vies relativo", sim_fig("vies_rel_pct", "Viés relativo nos perfis censurados (%)", TRUE,
  "fig_4-4_simulacao_vies.png",
  "Viés relativo da predição nos perfis censurados artificialmente, por mecanismo e proporção de censura (valores negativos indicam subestimação)"))
bloco("Simulacao: CCC", sim_fig("ccc", "CCC nos perfis censurados", FALSE,
  "fig_4-4_simulacao_ccc.png",
  "CCC da predição nos perfis censurados artificialmente, por mecanismo e proporção de censura"))

bloco("Calibracao dos intervalos de predicao", {
  cb <- ler("08b_cobertura.csv")
  cb[, `:=`(lim = rot_lim(limite), modelo = factor(modelo, levels = c("IPC-RF", "RF casos completos")))]
  g <- ggplot(cb, aes(nivel, picp_completos, colour = modelo)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.3, colour = "grey40") +
    geom_line(linewidth = 0.6) + geom_point(size = 1.8) +
    facet_wrap(~ lim) + coord_equal(xlim = c(0.45, 1), ylim = c(0.45, 1)) +
    scale_colour_manual(values = CORES_MODELO[c("IPC-RF", "RF casos completos")]) +
    scale_x_continuous(breaks = seq(0.5, 1, 0.1), labels = pct_br(accuracy = 1)) +
    scale_y_continuous(breaks = seq(0.5, 1, 0.1), labels = pct_br(accuracy = 1)) +
    labs(x = "Nível nominal do intervalo de predição", y = "Cobertura nos perfis completos", colour = NULL) +
    theme_tcc()
  fig(g, "fig_4-6_calibracao_ip.png", "4.6",
      "Cobertura observada dos intervalos de predição de 50, 80, 90 e 95 % nos perfis completos (a linha tracejada indica a cobertura ideal)", 9)
})

bloco("Intervalos de predicao de 90 % por perfil (IPC-RF)", {
  ip <- ler("08b_incerteza_pred.csv")[modelo == "IPC-RF" & evento == 1]
  kv("     Completos com estoque < 100 g/m2 (fora do desenho)", paste(ip[obs < 100, .N, by = limite][, paste0(limite, " cm: ", N)], collapse = "; "))
  set.seed(2026)
  da <- ip[obs >= 100][, .SD[sample(.N, min(.N, 150))], by = limite]
  da[, lim := rot_lim(limite)]
  da[, ordem := frank(pred, ties.method = "first"), by = limite]
  da[, situacao := factor(fifelse(obs >= q050 & obs <= q950, "Dentro do IP", "Fora do IP"),
                          levels = c("Dentro do IP", "Fora do IP"))]
  g <- ggplot(da, aes(ordem)) +
    geom_linerange(aes(ymin = q050, ymax = q950), colour = "grey70", linewidth = 0.4) +
    geom_point(aes(y = pred), colour = CORES_MODELO[["IPC-RF"]], size = 0.9) +
    geom_point(aes(y = obs, shape = situacao), size = 1, colour = "black") +
    facet_wrap(~ lim, scales = "free") +
    scale_y_log10(labels = num_br(accuracy = 1)) +
    scale_shape_manual(values = c("Dentro do IP" = 1, "Fora do IP" = 4)) +
    labs(x = "Perfis completos (amostra de 150, ordenados pela predição)",
         y = "Estoque de COS (g/m², escala log)", shape = "Observado") + theme_tcc() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  fig(g, "fig_4-6_ip_perfis.png", "4.6",
      "Intervalos de predição de 90 % do IPC-RF (barras), predição (pontos laranja) e estoque observado em uma amostra de perfis completos", 9)
})

# =============================================================================
secao("5. Sensibilidade (apendice)")
# =============================================================================

bloco("Sensibilidade conjunta: RF, RSF e GAM", {
  s3 <- ler("03b_sensibilidade.csv"); s4 <- ler("04b_sensibilidade.csv")[elo == "rmst_p95"]
  s6 <- ler("06b_sensibilidade_gam.csv")
  var_rmse <- function(d, base_d, grupo, rotulo) {
    b <- base_d[, .(limite, rb = rmse)]
    m <- merge(d, b, by = "limite")
    m[, .(grupo = grupo, config = rotulo(m), limite, var = 100 * (rmse - rb) / rb)]
  }
  imp <- c(mediana = "Imputação: mediana", knn_k10 = "Imputação: KNN, k = 10", missforest = "Imputação: missForest")
  r1 <- var_rmse(s3[experimento == "imputacao" & imputacao != "knn_k5"],
                 s3[experimento == "imputacao" & imputacao == "knn_k5"], "RF", function(m) unname(imp[m$imputacao]))
  r2 <- var_rmse(s3[experimento == "hiperparam" & config != "base (03)"],
                 s3[experimento == "hiperparam" & config == "base (03)"], "RF",
                 function(m) { x <- sub("arvores", "árvores", m$config, fixed = TRUE)
                               x <- sub("raiz(p)", "√p", x, fixed = TRUE); sub("no minimo", "nó mínimo", x, fixed = TRUE) })
  r3 <- var_rmse(s4[config != "Base (04)"], s4[config == "Base (04)"], "RSF", function(m) m$config)
  r4 <- var_rmse(s6[config != "Base (06)"], s6[config == "Base (06)"], "GAM", function(m) m$config)
  sen <- rbind(r1, r2, r3, r4)
  sen[, `:=`(grupo = factor(grupo, levels = c("RF", "RSF", "GAM")), lim = rot_lim(limite))]
  LIM_X <- c(-4, 12)
  sen[, `:=`(fora = var > LIM_X[2] | var < LIM_X[1], x = pmin(pmax(var, LIM_X[1]), LIM_X[2]))]
  sen[, rot := fifelse(fora, paste0(fifelse(var > 0, "+", ""), formatC(round(var), format = "d", big.mark = "."),
                                    " % (instável)"), NA_character_)]
  print(sen[order(grupo, config, limite), .(grupo, config, limite, var = round(var, 1))])
  g <- ggplot(sen, aes(x, config, colour = lim, shape = lim)) +
    geom_vline(xintercept = 0, linewidth = 0.3) +
    geom_point(size = 2) +
    geom_text(aes(label = rot), hjust = 1.05, vjust = 1.9, size = 2.4,
              family = FONTE_FIG, na.rm = TRUE, show.legend = FALSE, colour = "black") +
    facet_grid(grupo ~ ., scales = "free_y", space = "free_y") +
    scale_colour_manual(values = CORES_LIM[1:2]) +
    scale_x_continuous(limits = LIM_X, breaks = seq(-4, 12, 4), labels = function(x) paste0(x, " %")) +
    labs(x = "Variação do RMSE em relação à configuração usada no modelo (%)", y = NULL,
         colour = NULL, shape = NULL) + theme_tcc(base_size = 9)
  fig(g, "fig_apA_sensibilidade.png", "Apêndice / 4.2",
      "Variação do RMSE nas análises de sensibilidade do RF, RSF e GAM em relação à configuração usada (valores fora da escala indicam configurações instáveis)", 14)
})

# --- 6. Índice ----------------------------------------------------------------
secao("6. Indice das figuras")
idx <- rbindlist(indice)
print(idx[, .(arquivo, secao)])
fwrite(idx, file.path(dir_tab, "09_indice_figuras.csv"))
kv("Figuras geradas", nrow(idx))
kv("Figuras com erro", if (length(falhas)) paste(falhas, collapse = "; ") else "nenhuma")
cat("  Pasta: outputs/figuras_finais/ ; legendas sugeridas em outputs/tabelas/09_indice_figuras.csv\n")
cat("  As figuras antigas (fig1_..., fig10_...) dessa pasta sao da versao anterior e podem ser apagadas.\n")
finalizar_log()
