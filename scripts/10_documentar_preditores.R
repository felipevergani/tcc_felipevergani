# =============================================================================
# 10_documentar_preditores.R  —  Inventário das covariáveis e importância no
#                                 modelo final (IPC-RF)
# Autor: Felipe Brun Vergani (2026)
# TCC: Aprendizado de Máquina na Modelagem de Dados Censurados (estoque de COS)
# -----------------------------------------------------------------------------
# Parte A — Inventário: para cada covariável usada, registra grupo, tipo,
#   unidade, conjunto (base ou ampliado), limite em que entra, modelos que a
#   usam, percentual de faltantes imputados, resumo (mínimo, mediana e máximo,
#   ou número de níveis) e a descrição do dicionário docs/variables.txt. Os
#   grupos e listas são os mesmos do 02_preprocess.R e do 06_gam.R, e o script
#   confere se coincidem com meta_preditores.rds, avisando se houver divergência.
# Parte B — Importância por permutação do IPC-RF ajustado com todos os perfis
#   (pesos IPCW de Kaplan-Meier, valor mínimo 0,05, truncamento no p99, 500
#   árvores, mtry = p/3, como no 05). É descritiva: mostra quais covariáveis o
#   modelo usa, e não mede desempenho (medido na validação cruzada). A
#   importância também é somada por grupo de covariáveis.
# Entradas: data/processed/perfil_sobrevivencia.rds, meta_preditores.rds, ambiente.rds
#           outputs/tabelas/02_faltantes_imputados.csv, docs/variables.txt
# Saídas:   outputs/tabelas/10_preditores.csv          inventário (uma linha por covariável)
#           outputs/tabelas/10_preditores_resumo.csv   contagem por grupo e conjunto
#           outputs/tabelas/10_importancia_ipcrf.csv   importância por covariável e limite
#           outputs/tabelas/10_importancia_grupos.csv  importância somada por grupo
#           outputs/figuras_finais/fig_apB_importancia_ipcrf.png
#           outputs/logs/10_documentar_preditores.log
# =============================================================================

# --- 0. Preparação -----------------------------------------------------------
pacotes <- c("here", "data.table", "survival", "ranger", "ggplot2", "patchwork")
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
here::i_am("scripts/10_documentar_preditores.R")
library(here); library(data.table); library(ggplot2); library(patchwork)
source(here("R", "tema_figuras.R"))
source(here("R", "log.R"))
iniciar_log("10_documentar_preditores")   # copia a saída do Console em outputs/logs/

dir_tab <- here("outputs", "tabelas"); dir_ff <- here("outputs", "figuras_finais")
dir.create(dir_ff, showWarnings = FALSE, recursive = TRUE)
.linha <- function(ch = "=", n = 78) cat(strrep(ch, n), "\n", sep = "")
secao  <- function(txt) { cat("\n"); .linha("="); cat("  ", toupper(txt), "\n", sep = ""); .linha("=") }
kv     <- function(k, v) cat(sprintf("  %-46s %s\n", paste0(k, ":"), v))
options(width = 200)

# --- Configuração -------------------------------------------------------------
set.seed(2026)
LIMITES        <- c(30, 100)
CALC_IMPORTANCIA <- TRUE    # FALSE: apenas o inventário (parte A), sem ajustar modelos
NTREE <- 500; G_FLOOR <- 0.05; W_TRUNC_Q <- 0.99          # iguais aos do 05
amb_rds <- here("data", "processed", "ambiente.rds")
N_CORES <- if (file.exists(amb_rds)) readRDS(amb_rds)$N_CORES else
             max(1L, parallel::detectCores() - 1L)

# Grupos: as mesmas listas do 02_preprocess.R
terreno  <- c("altitude","convergence","cti","dev_magnitude","eastness","elev_stdev",
              "geomorphon","hand","northness","pcurv","roughness","slope","spi")
espacial <- c("coord_x_utm","coord_y_utm")
contexto <- c("lulc","bioma_nome","rockyIndex","sandyIndex","black_soils")
classes  <- c("Acrisols","Alisols","Arenosols","Chernozems","Ferralsols","Gleysols",
              "Histosols","Leptosols","Lixisols","Luvisols","Nitisols","Phaeozems",
              "Planosols","Plinthosols","Podzols","Regosols","Stagnosols","Umbrisols","Vertisols")
# Termos do GAM: as mesmas listas do 06_gam.R (coordenadas entram como s(x, y))
GAM_SUAVE <- c("altitude", "slope", "cti", "hand", "convergence", "roughness", "spi",
               "elev_stdev", "dev_magnitude", "northness", "eastness", "pcurv",
               "rockyIndex", "sandyIndex")
GAM_FATOR <- c("bioma_nome", "lulc")

GRUPOS <- c("Terreno e relevo", "Coordenadas (UTM)", "Contexto ambiental",
            "Classes de solo (probabilidade, SoilGrids)", "Províncias geológicas",
            "SoilGrids por camada", "Cumulativas SoilGrids até L", "Indicadores de faltante")
grupo_de <- function(v) {
  fcase(v %in% terreno, GRUPOS[1], v %in% espacial, GRUPOS[2], v %in% contexto, GRUPOS[3],
        v %in% classes, GRUPOS[4], grepl("Prov$", v), GRUPOS[5],
        grepl("^(bdod|clay|sand|soc|cfvo)_[0-9]+_[0-9]+cm$", v), GRUPOS[6],
        grepl("^sg_", v), GRUPOS[7], grepl("^flag_na_", v), GRUPOS[8], default = "Outro")
}
unidade_de <- function(v) {
  fcase(grepl("^bdod_", v), "cg/cm³", grepl("^soc_", v), "dg/kg", grepl("^(clay|sand)_", v), "g/kg",
        grepl("^cfvo_", v), "cm³/dm³", grepl("^sg_soc_stock_", v), "g/m²",
        grepl("^sg_(terrafina|argila|areia)_", v), "kg/m²", grepl("^sg_cfvo_", v), "L/m²",
        v %in% classes, "probabilidade (%)", v %in% espacial, "m", v == "altitude", "m",
        v == "rockyIndex", "m", grepl("Prov$|^flag_na_", v), "0/1", default = "")
}

# --- 1. Dados ----------------------------------------------------------------
secao("1. Carregar dados")
perfil <- readRDS(here("data", "processed", "perfil_sobrevivencia.rds"))
meta   <- readRDS(here("data", "processed", "meta_preditores.rds"))
stopifnot(!is.null(meta$cumulativas), !is.null(meta$preditores_base))
flags  <- grep("^flag_na_", names(perfil), value = TRUE)
cums   <- unlist(meta$cumulativas, use.names = FALSE)
kv("Perfis", nrow(perfil))
kv("Conjunto base (IC)", length(meta$preditores_base))
kv("SoilGrids por camada", length(meta$soilgrids))
kv("Cumulativas por limite", paste(lengths(meta$cumulativas), collapse = " / "))
kv("Indicadores de faltante", length(flags))

# Conferência: grupos acima × seleção gravada pelo 02
fora <- setdiff(meta$preditores_base, c(terreno, espacial, contexto, classes, grep("Prov$", meta$preditores_base, value = TRUE)))
if (length(fora)) kv("AVISO: preditores do 02 fora dos grupos", paste(fora, collapse = ", "))
faltam <- setdiff(c(terreno, espacial, contexto, classes), meta$preditores_base)
if (length(faltam)) kv("Listados aqui mas ausentes no 02", paste(faltam, collapse = ", "))

# =============================================================================
secao("Parte A — Inventario das covariaveis")
# =============================================================================
todas <- unique(c(meta$preditores, cums, flags))
inv <- data.table(variavel = todas)
inv[, `:=`(grupo = grupo_de(variavel), unidade = unidade_de(variavel))]
inv[, tipo := fifelse(variavel %in% meta$categoricas, "categórica",
              fifelse(grepl("^flag_na_|Prov$", variavel), "indicadora (0/1)", "numérica"))]
inv[, conjunto := fifelse(variavel %in% meta$preditores_base |
                          (grepl("^flag_na_", variavel) & variavel != "flag_na_soilgrids"),
                          "base e ampliado", "só ampliado")]
inv[, limite := fifelse(grepl("_30$", variavel) & grepl("^sg_", variavel), "0–30 cm",
                fifelse(grepl("_100$", variavel) & grepl("^sg_", variavel), "0–100 cm", "ambos"))]
inv[, modelos_rf := "RF, RF casos completos, IPC-RF, RSF"]
inv[, gam := fcase(variavel %in% c(GAM_SUAVE, espacial), "sim (base e ampliado)",
                   variavel %in% GAM_FATOR, "sim, como fator (base e ampliado)",
                   variavel %in% meta$cumulativas[["100"]], "sim (só ampliado)", default = "não")]

# Percentual de faltantes imputados (antes da imputação, gravado pelo 02)
fa <- fread(file.path(dir_tab, "02_faltantes_imputados.csv"))
inv <- merge(inv, fa[, .(variavel, faltantes_pct = round(100 * prop_na, 2))], by = "variavel", all.x = TRUE)
inv[is.na(faltantes_pct), faltantes_pct := 0]
inv[grepl("^sg_", variavel), faltantes_pct := NA]       # derivadas calculadas depois da imputação

# Resumo de cada covariável nos perfis (valores já imputados, como entram nos modelos)
resumo <- rbindlist(lapply(todas, function(v) {
  x <- perfil[[v]]
  if (is.factor(x) || is.character(x))
    data.table(variavel = v, minimo = NA_real_, mediana = NA_real_, maximo = NA_real_,
               niveis = uniqueN(x[!is.na(x)]))
  else data.table(variavel = v, minimo = signif(min(x, na.rm = TRUE), 4),
                  mediana = signif(median(x, na.rm = TRUE), 4),
                  maximo = signif(max(x, na.rm = TRUE), 4), niveis = NA_integer_)
}))
inv <- merge(inv, resumo, by = "variavel")

# Descrição do dicionário (linhas do tipo:  "nome", # descrição)
lin <- readLines(here("docs", "variables.txt"), warn = FALSE, encoding = "UTF-8")
mm  <- regmatches(lin, regexec('"([^"]+)"\\s*,?\\s*#\\s*(.*)$', lin))
dic <- rbindlist(lapply(mm, function(x) if (length(x) == 3)
  data.table(variavel = x[2], descricao_dicionario = trimws(x[3])) else NULL))
dic <- unique(dic, by = "variavel")
# SoilGrids por camada: descrição do prefixo; derivadas: descrição própria
inv <- merge(inv, dic, by = "variavel", all.x = TRUE)
desc_deriv <- c(sg_soc_stock = "estoque de COS do SoilGrids acumulado até L",
                sg_terrafina = "massa de terra fina do SoilGrids acumulada até L",
                sg_argila = "massa de argila do SoilGrids acumulada até L",
                sg_areia = "massa de areia do SoilGrids acumulada até L",
                sg_cfvo = "volume de fragmentos grossos do SoilGrids acumulado até L")
inv[grepl("^sg_", variavel), descricao_dicionario := desc_deriv[sub("_[0-9]+$", "", variavel)]]
inv[grepl("^flag_na_", variavel), descricao_dicionario :=
      paste0("1 = valor originalmente ausente e imputado por KNN (", sub("^flag_na_", "", variavel), ")")]
pref <- dic[, .(prefixo = sub("_[0-9]+_[0-9]+cm$", "", variavel), d = descricao_dicionario)][
  grepl("^(bdod|clay|sand|soc|cfvo)$", prefixo)][, .SD[1], by = prefixo]
for (i in seq_len(nrow(pref)))
  inv[is.na(descricao_dicionario) & startsWith(variavel, paste0(pref$prefixo[i], "_")),
      descricao_dicionario := pref$d[i]]
kv("Covariaveis sem descricao no dicionario", inv[is.na(descricao_dicionario), .N])

inv[, grupo := factor(grupo, levels = c(GRUPOS, "Outro"))]
setorder(inv, grupo, variavel)
setcolorder(inv, c("variavel", "grupo", "tipo", "unidade", "conjunto", "limite", "modelos_rf", "gam",
                   "faltantes_pct", "minimo", "mediana", "maximo", "niveis", "descricao_dicionario"))
fwrite(inv, file.path(dir_tab, "10_preditores.csv"))
kv("Inventario gravado", sprintf("%d covariaveis -> 10_preditores.csv", nrow(inv)))

# Número de covariáveis por grupo em cada modelo (as cumulativas existem para
# 30 e 100 cm, mas cada modelo usa apenas as do seu limite)
conta <- function(d) d[, .(n = if (all(limite == "ambos")) as.numeric(.N) else .N / 2), by = grupo]
res <- merge(conta(inv)[, .(grupo, n_ampliado = n)],
             conta(inv[conjunto == "base e ampliado"])[, .(grupo, n_base = n)], by = "grupo", all.x = TRUE)
res[is.na(n_base), n_base := 0]
res[, exemplos := vapply(as.character(grupo), function(g)
  paste(head(inv[grupo == g, variavel], 4), collapse = ", "), character(1))]
print(res[, .(grupo, n_base, n_ampliado, exemplos)])
sem_flag <- res[grupo != "Indicadores de faltante"]
kv("Total por modelo — conjunto base", sprintf("%d (+ %d indicadores)",
   as.integer(sum(sem_flag$n_base)), as.integer(res[grupo == "Indicadores de faltante", n_base])))
kv("Total por modelo — conjunto ampliado", sprintf("%d (+ %d indicadores)",
   as.integer(sum(sem_flag$n_ampliado)), as.integer(res[grupo == "Indicadores de faltante", n_ampliado])))
fwrite(res[, .(grupo, n_base, n_ampliado, exemplos)], file.path(dir_tab, "10_preditores_resumo.csv"))

# =============================================================================
if (CALC_IMPORTANCIA) {
secao("Parte B — Importancia por permutacao do IPC-RF (todos os perfis)")
# =============================================================================
imp <- list()
for (L in LIMITES) {
  alvo   <- perfil[[paste0("alvo_", L)]]
  ok     <- is.finite(alvo)
  tempo  <- alvo[ok]
  evento <- as.integer(perfil$tempo_espessura[ok] >= L | perfil$evento_rock[ok] == 1)
  feats  <- c(meta$preditores, meta$cumulativas[[as.character(L)]], flags)   # conjunto ampliado
  X      <- as.data.frame(perfil[ok, ..feats])
  # Pesos IPCW (iguais aos do 05)
  km   <- survival::survfit(survival::Surv(tempo, 1 - evento) ~ 1)
  comp <- evento == 1
  idx  <- findInterval(tempo[comp], km$time, left.open = TRUE)
  g    <- ifelse(idx == 0, 1, km$surv[pmax(idx, 1)])
  w    <- 1 / pmax(g, G_FLOOR); w <- pmin(w, quantile(w, W_TRUNC_Q))
  t0 <- Sys.time()
  m <- ranger::ranger(x = X[comp, , drop = FALSE], y = tempo[comp], num.trees = NTREE,
                      mtry = max(1L, floor(length(feats) / 3)), case.weights = w,
                      importance = "permutation", num.threads = N_CORES,
                      respect.unordered.factors = "order", seed = 2026)
  kv(sprintf("%d cm: perfis completos / covariaveis", L), sprintf("%d / %d", sum(comp), length(feats)))
  kv(sprintf("%d cm: tempo", L), sprintf("%.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  vi <- data.table(limite = L, variavel = names(m$variable.importance), importancia = m$variable.importance)
  vi[, `:=`(importancia_rel = 100 * pmax(importancia, 0) / sum(pmax(importancia, 0)),
            grupo = grupo_de(variavel))]
  imp[[length(imp) + 1]] <- vi
}
imp <- rbindlist(imp)
setorder(imp, limite, -importancia)
imp[, posicao := seq_len(.N), by = limite]
fwrite(imp, file.path(dir_tab, "10_importancia_ipcrf.csv"))
cat("\n  10 covariaveis mais importantes:\n")
print(imp[posicao <= 10, .(limite, posicao, variavel, grupo, importancia_rel = round(importancia_rel, 1))])

gi <- imp[, .(importancia_rel = sum(importancia_rel), n = .N), by = .(limite, grupo)]
setorder(gi, limite, -importancia_rel)
fwrite(gi, file.path(dir_tab, "10_importancia_grupos.csv"))
cat("\n  Importancia somada por grupo (% do total):\n")
print(gi[, .(limite, grupo, n, importancia_rel = round(importancia_rel, 1))])
cat("  Leitura: soma da importancia por permutacao (negativos = 0); grupos com mais\n",
    " covariaveis tendem a somar mais — comparar tambem a media por covariavel.\n")

# Figura: 15 covariáveis mais importantes por limite (a) e importância por grupo (b)
lim_lab <- function(L) factor(sprintf("0–%d cm", L), levels = c("0–30 cm", "0–100 cm"))
cores_grupo <- setNames(c("#999999", "#56B4E9", "#009E73", "#CC79A7", "#F0E442",
                          "#0072B2", "#D55E00", "#000000"), GRUPOS)
top <- imp[posicao <= 15][, `:=`(lim = lim_lab(limite), grupo = factor(grupo, levels = GRUPOS))]
top[, rotulo := paste(variavel, limite, sep = "___")]
ga <- ggplot(top, aes(importancia_rel, reorder(rotulo, importancia_rel), fill = grupo)) +
  geom_col(width = 0.7) +
  facet_wrap(~ lim, scales = "free_y") +
  scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
  scale_x_continuous(labels = function(x) paste0(num_br(accuracy = 1)(x), " %"),
                     expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = cores_grupo, drop = TRUE) +
  guides(fill = guide_legend(ncol = 2)) +
  labs(x = "Importância relativa (% do total)", y = NULL, fill = NULL) +
  theme_tcc(base_size = 9)
gg <- copy(gi)[, `:=`(lim = lim_lab(limite), grupo = factor(grupo, levels = rev(GRUPOS)))]
gb <- ggplot(gg, aes(importancia_rel, grupo, fill = grupo)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = paste0(num_br(accuracy = 0.1)(importancia_rel), " %")), hjust = -0.1,
            size = 2.4, family = FONTE_FIG) +
  facet_wrap(~ lim) +
  scale_fill_manual(values = cores_grupo, guide = "none") +
  scale_x_continuous(labels = function(x) paste0(num_br(accuracy = 1)(x), " %"),
                     expand = expansion(mult = c(0, 0.25))) +
  labs(x = "Importância relativa somada por grupo (% do total)", y = NULL) +
  theme_tcc(base_size = 9)
# Uma única legenda (a do painel a); o painel b já traz o nome do grupo no eixo
g <- (ga / gb) + plot_layout(heights = c(1.4, 1)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
salvar_figura(g, "fig_apB_importancia_ipcrf.png", altura_cm = 20, pasta = dir_ff)

# Acrescenta a figura ao índice do 09, se ele existir
arq_idx <- file.path(dir_tab, "09_indice_figuras.csv")
if (file.exists(arq_idx)) {
  idx <- fread(arq_idx, encoding = "UTF-8")[arquivo != "fig_apB_importancia_ipcrf.png"]
  idx <- rbind(idx, data.table(arquivo = "fig_apB_importancia_ipcrf.png", secao = "Apêndice / 4.3",
    legenda_sugerida = "Importância por permutação das 15 covariáveis mais relevantes do IPC-RF (a) e importância somada por grupo de covariáveis (b), com o modelo ajustado com todos os perfis"))
  fwrite(idx, arq_idx)
}
}

finalizar_log()
