# =============================================================================
# 01_eda.R  —  Análise exploratória com foco na censura
# Autor: Felipe Brun Vergani (2026)
# TCC: Aprendizado de Máquina na Modelagem de Dados Censurados (estoque de COS)
# -----------------------------------------------------------------------------
# Caracteriza os dados e a estrutura de censura antes da modelagem.
# Entrada: data/raw/c3_2026_03_27_soildata_soc_modeling_survival.csv
# Saídas:  outputs/figuras/*.png e outputs/tabelas/*.csv, entre elas
#          01_tabela1_censura.csv (Tabela 1 do TCC) e 01_censura_por_bioma.csv
# -----------------------------------------------------------------------------
# Usa as mesmas definições do 02_preprocess.R e dos modelos:
#  - as pseudoamostras (areia e rocha) são removidas;
#  - no limite L, o perfil é completo quando atinge L ou o contato lítico, e
#    censurado quando a amostragem termina antes de L sem atingir a rocha;
#  - perfis sem nenhuma camada até L (a 1ª camada já ultrapassa L) ficam fora
#    do limite L, pois o estoque até exatamente L não é observável sem
#    interpolação;
#  - os biomas são reunidos em 4 grupos: Amazônia, Cerrado + Pantanal,
#    Mata Atlântica + Pampa e Caatinga.
# =============================================================================

# --- 0. Preparação -----------------------------------------------------------
pacotes <- c("here", "data.table", "ggplot2")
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
here::i_am("scripts/01_eda.R")
library(here)
library(data.table)
library(ggplot2)

source(here("R", "helper.R"))
source(here("R", "tema_figuras.R"))   # padrão visual das figuras (ggplot2 + ragg)

dir_fig <- here("outputs", "figuras")
dir_tab <- here("outputs", "tabelas")
dir.create(dir_fig, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_tab, showWarnings = FALSE, recursive = TRUE)

# --- Funções de saída formatada no Console ----------------------------------
.linha    <- function(ch = "=", n = 78) cat(strrep(ch, n), "\n", sep = "")
secao     <- function(txt) { cat("\n"); .linha("="); cat("  ", toupper(txt), "\n", sep = ""); .linha("=") }
subsecao  <- function(txt) cat("\n-- ", txt, " ", strrep("-", max(0, 70 - nchar(txt))), "\n", sep = "")
kv        <- function(k, v) cat(sprintf("  %-42s %s\n", paste0(k, ":"), v))
num       <- function(x) format(x, big.mark = ".", decimal.mark = ",")
pct       <- function(x) sprintf("%.1f%%", 100 * x)
salva_tab <- function(dt, nome) {
  fp <- file.path(dir_tab, nome)
  fwrite(dt, fp)
  cat(sprintf("  [tabela salva] %s\n", fp))
}
salva_fig <- function(plot, nome, w = 16, h = 9) {   # largura e altura em cm
  salvar_figura(plot, nome, largura_cm = w, altura_cm = h, pasta = dir_fig)
}

# Limites de profundidade de interesse (cm)
LIMITES <- c(30, 100)
REMOVER_PSEUDO <- TRUE   # mesma regra do 02_preprocess.R

# Grupo de bioma; a busca usa prefixos sem acento para evitar problemas de codificação
grupo_bioma <- function(b) {
  b <- as.character(b)
  fifelse(grepl("Amaz", b, useBytes = TRUE), "Amazonia",
  fifelse(grepl("Cerrado|Pantanal", b, useBytes = TRUE), "Cerrado + Pantanal",
  fifelse(grepl("Mata Atl|Pampa", b, useBytes = TRUE), "Mata Atlantica + Pampa",
  fifelse(grepl("Caatinga", b, useBytes = TRUE), "Caatinga", NA_character_))))
}

# --- 1. Leitura --------------------------------------------------------------
secao("1. Leitura dos dados")
arq <- here("data", "raw", "c3_2026_03_27_soildata_soc_modeling_survival.csv")
dt  <- fread(arq)
kv("Arquivo", basename(arq))
kv("Dimensoes (linhas x colunas)", sprintf("%d x %d", nrow(dt), ncol(dt)))

dt[, pseudo := as.integer((PSEUDOSAND_index %in% 1) | (PSEUDOROCK_index %in% 1))]
kv("Perfis pseudo-amostra (sand/rock)", sprintf("%d (%d camadas)",
   uniqueN(dt[pseudo == 1, id]), dt[pseudo == 1, .N]))
if (REMOVER_PSEUDO) {
  dt <- dt[pseudo == 0]
  kv("Apos remover pseudo-amostras", sprintf("%s camadas / %s perfis",
     num(nrow(dt)), num(uniqueN(dt$id))))
}
dt[, is_rock_lgl := toupper(as.character(is_rock)) == "TRUE"]

# --- 2. Visão geral ----------------------------------------------------------
secao("2. Visao geral")
subsecao("summary_soildata() (helper do coorientador)")
summary_soildata(dt)

subsecao("Contagens principais")
kv("Camadas (linhas)", num(nrow(dt)))
kv("Perfis unicos (id)", num(uniqueN(dt$id)))
kv("Datasets (dataset_id)", uniqueN(dt$dataset_id))
kv("Preditores/colunas", ncol(dt))
cpp <- dt[, .N, by = id]$N
kv("Camadas por perfil (min/mediana/max)", sprintf("%d / %.0f / %d", min(cpp), median(cpp), max(cpp)))

# --- 3. Controle de qualidade (integridade das camadas) ----------------------
secao("3. Controle de qualidade das camadas")
subsecao("Profundidades iguais (espessura zero)")
qc_eq  <- check_equal_depths(dt)
subsecao("Profundidades invertidas ou negativas")
qc_inv <- check_depth_inversion(dt)
subsecao("Camadas repetidas")
qc_rep <- check_repeated_layer(dt)
subsecao("Camadas faltantes (lacunas verticais)")
qc_miss <- any_missing_layer(dt)
subsecao("Coordenadas duplicadas")
suppressWarnings(check_equal_coordinates(dt))

qc_resumo <- data.table(
  verificacao = c("profund_sup == profund_inf", "profund invertida/negativa",
                  "camadas repetidas", "lacunas verticais"),
  n_ocorrencias = c(nrow(qc_eq), nrow(qc_inv), nrow(qc_rep),
                    if (is.null(qc_miss)) 0L else nrow(qc_miss))
)
subsecao("Resumo do QC")
print(qc_resumo)
salva_tab(qc_resumo, "01_qc_resumo.csv")

# --- 4. Distribuição da profundidade -----------------------------------------
secao("4. Distribuicao de profundidade")
subsecao("profund_inf (limite inferior de cada camada)")
print(summary(dt$profund_inf))

prof_max <- dt[, .(prof_max = max(profund_inf)), by = id]
subsecao("Profundidade maxima por perfil")
print(summary(prof_max$prof_max))

g_hist <- ggplot(prof_max, aes(prof_max)) +
  geom_histogram(binwidth = 5, boundary = 0, fill = "#0072B2", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = LIMITES, linetype = 2, linewidth = 0.4) +
  annotate("text", x = LIMITES, y = Inf, label = paste(LIMITES, "cm"), vjust = 1.5,
           hjust = ifelse(LIMITES >= 100, 1.1, -0.1), size = 3, family = FONTE_FIG) +
  scale_x_continuous(breaks = seq(0, 100, 10)) +
  scale_y_continuous(labels = num_br(), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Profundidade máxima amostrada (cm)", y = "Número de perfis") +
  theme_tcc()
salva_fig(g_hist, "01_hist_prof_max.png")

# --- 5. Quantificação da censura (Tabela 1) ---------------------------------
secao("5. Quantificacao da censura a direita (Tabela 1)")
perfil <- dt[, .(prof_max   = max(profund_inf),
                 prof_min   = min(profund_inf),          # limite inferior da 1ª camada
                 tem_rocha  = any(is_rock_lgl, na.rm = TRUE),
                 bioma      = bioma_nome[which(!is.na(bioma_nome))[1]]), by = id]
perfil[, grupo := grupo_bioma(bioma)]

cens_por_limite <- function(d, L) {
  d <- d[prof_min <= L]                                  # perfis com estoque observável até L
  completo <- d$prof_max >= L | d$tem_rocha
  data.table(limite = sprintf("0-%d cm", L), perfis = nrow(d),
             completos = sum(completo), censurados = sum(!completo),
             censura_pct = round(100 * mean(!completo), 1),
             fora_do_limite = NA_integer_)
}
tab1 <- rbindlist(lapply(LIMITES, function(L) {
  r <- cens_por_limite(perfil, L)
  r[, fora_do_limite := perfil[prof_min > L, .N]]
}))
subsecao("Tabela 1 - perfis completos e censurados por limite")
print(tab1)
cat("  completo = atingiu L ou contato litico | fora_do_limite = 1a camada ja passa de L\n")
salva_tab(tab1, "01_tabela1_censura.csv")

subsecao("Contato litico (is_rock)")
kv("Perfis com contato litico", sprintf("%d (%s)", perfil[tem_rocha == TRUE, .N],
   pct(mean(perfil$tem_rocha))))

d_cens <- melt(tab1, id.vars = "limite", measure.vars = c("completos", "censurados"))
d_cens[, situacao := factor(fifelse(variable == "completos", "Completos", "Censurados"),
                            levels = c("Censurados", "Completos"))]
d_cens[, limite := factor(sub("-", "–", limite), levels = sub("-", "–", tab1$limite))]
g_cens <- ggplot(d_cens, aes(limite, value, fill = situacao)) +
  geom_col(width = 0.55) +
  geom_text(aes(label = num_br()(value)), position = position_stack(vjust = 0.5),
            colour = "white", size = 3.2, family = FONTE_FIG) +
  scale_fill_manual(values = CORES_STATUS, breaks = c("Completos", "Censurados")) +
  scale_y_continuous(labels = num_br(), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Limite de profundidade", y = "Número de perfis", fill = NULL) +
  theme_tcc()
salva_fig(g_cens, "01_censura_barras.png", w = 12, h = 9)

# --- 6. Variável resposta ----------------------------------------------------
secao("6. Variavel resposta (soc_stock_gm2_cum_qmap)")
subsecao("Distribuicao do estoque cumulativo (camada mais profunda por perfil)")
alvo_perfil <- dt[order(profund_inf), .SD[.N], by = id,
                  .SDcols = c("profund_inf", "soc_stock_gm2_cum_qmap")]
print(summary(alvo_perfil$soc_stock_gm2_cum_qmap))

# Eixo x em escala logarítmica (distribuição muito assimétrica); estoque zero fica de fora
g_alvo <- ggplot(alvo_perfil[soc_stock_gm2_cum_qmap > 0], aes(soc_stock_gm2_cum_qmap)) +
  geom_histogram(bins = 60, fill = "#009E73", colour = "white", linewidth = 0.2) +
  scale_x_log10(labels = num_br(accuracy = 1)) +
  scale_y_continuous(labels = num_br(), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Estoque de COS acumulado até a base do perfil (g/m², escala logarítmica)",
       y = "Número de perfis") +
  theme_tcc()
salva_fig(g_alvo, "01_hist_alvo.png")

# --- 7. Faltantes nas covariáveis --------------------------------------------
secao("7. Faltantes nas covariaveis")
na_tab <- data.table(
  variavel = names(dt),
  n_na     = vapply(dt, function(x) sum(is.na(x)), integer(1))
)[, prop_na := round(n_na / nrow(dt), 4)][order(-prop_na)]
subsecao("Top 20 variaveis com mais faltantes")
print(na_tab[prop_na > 0][1:20])
salva_tab(na_tab, "01_faltantes_por_variavel.csv")

subsecao("Sobreposicao dos faltantes ambientais (nivel de camada)")
# Verifica se os faltantes de coordenadas, terreno e SoilGrids estão nos mesmos perfis
amb <- c("altitude", "coord_x_utm", "clay_00_05cm")
amb <- amb[amb %in% names(dt)]
if (length(amb) >= 2) {
  flags <- dt[, lapply(.SD, function(x) is.na(x)), .SDcols = amb]
  kv("Linhas com NA em TODAS as ambientais", sprintf("%d (%s)",
     sum(rowSums(flags) == length(amb)), pct(mean(rowSums(flags) == length(amb)))))
  kv("Linhas com NA em ALGUMA ambiental", sprintf("%d (%s)",
     sum(rowSums(flags) > 0), pct(mean(rowSums(flags) > 0))))
}

# --- 8. Distribuição espacial ------------------------------------------------
secao("8. Distribuicao espacial")
subsecao("Perfis e censura por grupo de bioma (D-REG)")
bioma_tab <- perfil[, .N, by = .(grupo, bioma)][order(grupo, -N)]
print(bioma_tab)
cens_bioma <- rbindlist(lapply(LIMITES, function(L)
  perfil[!is.na(grupo), cens_por_limite(.SD, L), by = grupo]))
cens_bioma[, fora_do_limite := NULL]
setorder(cens_bioma, limite, grupo)
print(cens_bioma)
kv("Perfis sem bioma", perfil[is.na(grupo), .N])
salva_tab(bioma_tab, "01_perfis_por_bioma.csv")
salva_tab(cens_bioma, "01_censura_por_bioma.csv")
pts <- unique(dt[!is.na(coord_x) & !is.na(coord_y), .(id, coord_x, coord_y)])
pts <- merge(pts, perfil[, .(id, grupo)], by = "id")
pts[, grupo := factor(rotulo_bioma(grupo), levels = names(CORES_BIOMA))]
# Limites oficiais dos biomas (IBGE, 2019), obtidos pelo pacote geobr e guardados
# em data/raw/biomas_ibge2019.gpkg, o que permite refazer o mapa sem internet.
# Se o arquivo não existir e o download falhar, o mapa é gerado só com os pontos
# e o script continua.
arq_biomas <- here("data", "raw", "biomas_ibge2019.gpkg")
biomas_sf <- tryCatch({
  if (!requireNamespace("sf", quietly = TRUE)) install.packages("sf")
  if (!file.exists(arq_biomas)) {
    if (!requireNamespace("geobr", quietly = TRUE)) install.packages("geobr")
    options(timeout = max(600, getOption("timeout")))   # tempo maior evita arquivo corrompido em download lento
    b <- geobr::read_biomes(year = 2019, simplified = TRUE, showProgress = FALSE)
    if (!inherits(b, "sf")) stop("download do geobr falhou (arquivo vazio ou corrompido)")
    b <- b[!grepl("Sistema Costeiro", b$name_biome), ]
    sf::st_write(b, arq_biomas, quiet = TRUE)
    cat("  [limites dos biomas salvos] data/raw/biomas_ibge2019.gpkg\n")
  }
  sf::st_read(arq_biomas, quiet = TRUE)
}, error = function(e) {
  cat("  (aviso: limites dos biomas nao carregados -", conditionMessage(e), ")\n",
      "  O mapa sera salvo so com os pontos. Para tentar de novo: reinicie o R\n",
      "  (Session > Restart R) e rode o 01 outra vez.\n")
  NULL
})
g_map <- ggplot()
if (!is.null(biomas_sf))
  g_map <- g_map + geom_sf(data = biomas_sf, fill = "grey97", colour = "grey45", linewidth = 0.25)
g_map <- g_map +
  geom_point(data = pts, aes(coord_x, coord_y, colour = grupo), size = 0.35, alpha = 0.6) +
  scale_colour_manual(values = CORES_BIOMA, drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1), nrow = 2)) +
  labs(x = "Longitude", y = "Latitude", colour = NULL) +
  theme_tcc() + theme(axis.line = element_blank())
g_map <- g_map + (if (!is.null(biomas_sf)) coord_sf(expand = FALSE) else coord_quickmap())
salva_fig(g_map, "01_mapa_perfis.png", w = 16, h = 15)

# --- 9. Viés de subestimação ------------------------------------------------
secao("9. Vies de subestimacao por censura")
# Usa os perfis completos que atingem pelo menos 100 cm para estimar quanto do
# estoque de 0-100 cm seria perdido se a amostragem parasse antes desse limite.
estoque_ate <- function(d, cap) {
  d[profund_inf <= cap, .(s = if (.N > 0) max(soc_stock_gm2_cum_qmap) else NA_real_), by = id]
}
completos <- prof_max[prof_max >= 100, id]
if (length(completos) > 0) {
  dc  <- dt[id %in% completos]
  s30  <- estoque_ate(dc, 30);  setnames(s30,  "s", "s30")
  s100 <- estoque_ate(dc, 100); setnames(s100, "s", "s100")
  comp <- merge(s30, s100, by = "id")[!is.na(s30) & !is.na(s100) & s100 > 0]
  comp[, frac_capturada_0_30 := s30 / s100]
  subsecao(sprintf("Entre %d perfis completos (>=100 cm)", nrow(comp)))
  kv("Fracao media do estoque 0-100 capturada em 0-30", pct(mean(comp$frac_capturada_0_30)))
  kv("Fracao mediana", pct(median(comp$frac_capturada_0_30)))
  kv("Subestimacao media ao parar em 30 cm", pct(1 - mean(comp$frac_capturada_0_30)))
  salva_tab(comp, "01_vies_subestimacao_completos.csv")
}

secao("EDA concluida")
cat("  Figuras em outputs/figuras/  |  Tabelas em outputs/tabelas/\n\n")
