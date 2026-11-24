# =============================================================================
# 02_preprocess.R  —  Preparação dos dados e estrutura de sobrevivência
# Autor: Felipe Brun Vergani (2026)
# TCC: Aprendizado de Máquina na Modelagem de Dados Censurados (estoque de COS)
# -----------------------------------------------------------------------------
# Gera as tabelas de modelagem, o par (tempo, evento) de cada perfil e as dobras
# da validação cruzada espacial usadas pelos scripts 03 a 10.
# Entrada: data/raw/c3_2026_03_27_soildata_soc_modeling_survival.csv
# Saídas:  data/processed/perfil_sobrevivencia.rds  (1 linha por perfil)
#          data/processed/camada_profvar.rds        (1 linha por camada)
#          data/processed/dobras_espaciais.rds      (perfil -> dobra)
#          outputs/tabelas/02_*.csv
# -----------------------------------------------------------------------------
# Definições usadas:
#  - Preditores: apenas covariáveis ambientais e espaciais disponíveis em todo o
#    território. O conjunto base tem 54 covariáveis; o completo acrescenta 30
#    covariáveis do SoilGrids por camada e 5 cumulativas até L (seção 6b). As
#    propriedades medidas em laboratório no próprio perfil (carbono, argila,
#    densidade, pH etc.) e a classificação observada (ORDER/SUBORDER) ficam de
#    fora, pois não existem em locais sem amostragem e também são censuradas.
#  - Faltantes: perfis sem coordenadas são removidos (necessárias à validação
#    espacial); os demais faltantes dos preditores são imputados por KNN (k = 5),
#    com indicadores de valor imputado.
#  - Alvo no limite L: estoque acumulado até a última camada com profundidade
#    inferior <= L. A coluna cens_L marca os perfis com profundidade máxima
#    menor que L; nos modelos, os perfis com contato lítico antes de L são
#    tratados como completos.
#  - Validação cruzada espacial: cada conjunto de dados (dataset_id) fica
#    inteiro em uma única dobra.
#  - Pseudoamostras (sand-pseudo e rock-pseudo, sem covariáveis) são removidas
#    por PSEUDOSAND_index e PSEUDOROCK_index; os 317 contatos líticos (is_rock)
#    estão todos em perfis reais e não são afetados.
#  Duas variantes de evento são geradas:
#    A) atingiu o limite L (estoque de COS): evento_lim_L, cens_L, tempo_lim_L
#    B) contato lítico (espessura do solo): evento_rock, tempo_espessura
# =============================================================================

# --- 0. Preparação -----------------------------------------------------------
pacotes <- c("here", "data.table", "VIM")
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
here::i_am("scripts/02_preprocess.R")
library(here); library(data.table); library(VIM)
source(here("R", "helper.R"))
source(here("R", "cumulativas.R"))   # covariáveis cumulativas do SoilGrids

dir_tab  <- here("outputs", "tabelas"); dir.create(dir_tab, showWarnings = FALSE, recursive = TRUE)
dir_proc <- here("data", "processed");  dir.create(dir_proc, showWarnings = FALSE, recursive = TRUE)

.linha   <- function(ch = "=", n = 78) cat(strrep(ch, n), "\n", sep = "")
secao    <- function(txt) { cat("\n"); .linha("="); cat("  ", toupper(txt), "\n", sep = ""); .linha("=") }
subsecao <- function(txt) cat("\n-- ", txt, " ", strrep("-", max(0, 70 - nchar(txt))), "\n", sep = "")
kv       <- function(k, v) cat(sprintf("  %-46s %s\n", paste0(k, ":"), v))
pct      <- function(x) sprintf("%.1f%%", 100 * x)

set.seed(2026)
LIMITES <- c(30, 100)
K_FOLDS <- 10
K_KNN   <- 5             # número de vizinhos na imputação KNN
IMPUTACAO <- "knn"       # método de imputação: "knn" (usado) ou "mediana"
REMOVER_PSEUDO <- TRUE   # remove as pseudoamostras (sand-pseudo e rock-pseudo)

# --- 1. Leitura --------------------------------------------------------------
secao("1. Leitura")
dt <- fread(here("data", "raw", "c3_2026_03_27_soildata_soc_modeling_survival.csv"))
kv("Camadas x colunas", sprintf("%d x %d", nrow(dt), ncol(dt)))
kv("Perfis unicos", uniqueN(dt$id))

# Pseudoamostras sintéticas (sem covariáveis)
dt[, pseudo := as.integer((PSEUDOSAND_index %in% 1) | (PSEUDOROCK_index %in% 1))]
kv("Perfis pseudo (sand/rock)", uniqueN(dt[pseudo == 1, id]))
if (REMOVER_PSEUDO) {
  dt <- dt[pseudo == 0]
  kv("Pseudo removidas (REMOVER_PSEUDO=TRUE)", sprintf("restam %d perfis", uniqueN(dt$id)))
}

# --- 2. Seleção dos preditores ------------------------------------------------
secao("2. Selecao de preditores")
terreno   <- c("altitude","convergence","cti","dev_magnitude","eastness","elev_stdev",
               "geomorphon","hand","northness","pcurv","roughness","slope","spi")
espacial  <- c("coord_x_utm","coord_y_utm")
contexto  <- c("lulc","bioma_nome","rockyIndex","sandyIndex","black_soils")
classes   <- c("Acrisols","Alisols","Arenosols","Chernozems","Ferralsols","Gleysols",
               "Histosols","Leptosols","Lixisols","Luvisols","Nitisols","Phaeozems",
               "Planosols","Plinthosols","Podzols","Regosols","Stagnosols","Umbrisols","Vertisols")
provincias <- grep("Prov$", names(dt), value = TRUE)
soilgrids <- grep("^(bdod|clay|sand|soc|cfvo)_[0-9]+_[0-9]+cm$", names(dt), value = TRUE)  # só as camadas do SoilGrids (evita capturar soc_stock e soc_density, que são o alvo)

categoricas <- c("lulc","bioma_nome","geomorphon")   # variáveis tratadas como fator
preditores_base <- c(terreno, espacial, contexto, classes, provincias)   # conjunto base: 54 covariáveis
preditores_base <- preditores_base[preditores_base %in% names(dt)]
preditores  <- c(preditores_base, soilgrids)                           # conjunto completo: + 30 SoilGrids por camada

kv("Terreno", length(terreno)); kv("Espacial", length(espacial))
kv("Contexto", length(contexto)); kv("Classes de solo (prob.)", length(classes))
kv("Provincias geologicas", length(provincias))
kv("Subtotal (conjunto base da IC)", length(preditores_base))
kv("SoilGrids por profundidade", length(soilgrids))
kv("TOTAL de preditores (sem as cumulativas)", length(preditores))
cat("  (+ 5 cumulativas SoilGrids por limite, criadas na secao 6b)\n")
subsecao("Excluidos por vazamento (medidos na amostra) / meta")
excluidos_lab <- c("carbono","ctc","cec_clay_ratio","ph","dsi","dsi_upper","dsi_lower",
                   "argila","argila_upper","argila_lower","silte","silt_clay_ratio",
                   "areia","areia_upper","areia_lower","terrafina","esqueleto",
                   "coarse_upper","coarse_lower","vrc","STONY","ORGANIC","AHRZN","EHRZN",
                   "BHRZN","CHRZN","DENSIC","GLEY","ORDER","SUBORDER","STONESOL")
cat("  ", paste(excluidos_lab[excluidos_lab %in% names(dt)], collapse = ", "), "\n")

# ORDER, SUBORDER e STONESOL não entram: são classificações feitas no próprio perfil

# --- 3. Estrutura de sobrevivência -------------------------------------------
secao("3. Estrutura de sobrevivencia - DUAS variantes de evento")
# Variante B (espessura do solo, como em Chen et al., 2019): evento = contato lítico (is_rock)
dt[, is_rock_lgl := toupper(as.character(is_rock)) == "TRUE"]
perfil <- dt[, .(
  tempo_espessura = max(profund_inf),                          # profundidade máxima amostrada
  evento_rock     = as.integer(any(is_rock_lgl, na.rm = TRUE)) # 1 = contato lítico observado
), by = .(id, dataset_id)]
subsecao("Variante B (espessura): evento = is_rock")
kv("Perfis com evento (contato litico)", sprintf("%d (%s)", perfil[evento_rock==1,.N], pct(mean(perfil$evento_rock))))
kv("Perfis censurados (sem contato)",    sprintf("%d (%s)", perfil[evento_rock==0,.N], pct(mean(perfil$evento_rock==0))))
cat("  (Variante A - 'atingiu o limite L' - calculada por limite na secao 4)\n")

# --- 4. Alvo por limite de profundidade --------------------------------------
secao("4. Alvo e Variante A por limite de profundidade")
# estoque_ate(cap): estoque cumulativo de cada perfil até a profundidade 'cap'
estoque_ate <- function(cap) {
  dt[profund_inf <= cap, .(s = max(soc_stock_gm2_cum_qmap)), by = id]
}
for (L in LIMITES) {
  s <- estoque_ate(L); setnames(s, "s", paste0("alvo_", L))
  perfil <- merge(perfil, s, by = "id", all.x = TRUE)
  perfil[, (paste0("tempo_lim_", L))  := pmin(tempo_espessura, L)]          # tempo truncado em L
  perfil[, (paste0("evento_lim_", L)) := as.integer(tempo_espessura >= L)]  # 1 = atingiu L
  perfil[, (paste0("cens_", L))       := as.integer(tempo_espessura < L)]   # 1 = censurado no limite L
  perfil[, (paste0("logalvo_", L))    := log1p(get(paste0("alvo_", L)))]    # alvo em escala log
  kv(sprintf("Limite %d cm: censurados (Variante A)", L), sprintf("%d (%s)",
     perfil[get(paste0("cens_",L))==1,.N], pct(mean(perfil[[paste0("cens_",L)]]))))
  kv(sprintf("Limite %d cm: alvo NA (sem camada <= L)", L), perfil[is.na(get(paste0("alvo_",L))),.N])
}

# --- 5. Covariáveis ambientais por perfil ------------------------------------
secao("5. Anexar covariaveis (constantes por perfil)")
# Primeiro valor não ausente de cada preditor dentro do perfil
primeiro_naNA <- function(x) { i <- which(!is.na(x))[1]; x[if (is.na(i)) 1L else i] }  # preserva a classe da coluna (NA tipado se todos forem NA)
cov_perfil <- dt[, lapply(.SD, primeiro_naNA), by = id, .SDcols = preditores]
# Coordenadas geográficas para a validação espacial e os mapas (não são preditores)
geo <- dt[, .(coord_x = primeiro_naNA(coord_x), coord_y = primeiro_naNA(coord_y),
              bioma = primeiro_naNA(bioma_nome)), by = id]
perfil <- Reduce(function(a,b) merge(a,b,by="id",all.x=TRUE), list(perfil, cov_perfil, geo))
kv("Colunas na tabela de perfil", ncol(perfil))

# --- 6. Faltantes -------------------------------------------------------------
secao("6. Tratamento de faltantes")
n0 <- nrow(perfil)
perfil <- perfil[!is.na(coord_x) & !is.na(coord_y)]   # perfis sem coordenadas saem (necessárias à validação espacial)
kv("Perfis removidos por falta de coordenada", sprintf("%d (%s)", n0-nrow(perfil), pct((n0-nrow(perfil))/n0)))

# Guarda o estado anterior à imputação e os metadados (usados pelo 02b na comparação de métodos)
saveRDS(perfil, file.path(dir_proc, "perfil_pre_imputacao.rds"))
saveRDS(list(preditores = preditores, preditores_base = preditores_base,
             soilgrids = soilgrids, categoricas = categoricas),
        file.path(dir_proc, "meta_preditores.rds"))

# Indicadores de faltante (criados antes da imputação; não dependem do método) e imputação
# moda(x): valor mais frequente (usada para imputar variáveis categóricas)
moda <- function(x){ ux <- unique(x[!is.na(x)]); ux[which.max(tabulate(match(x, ux)))] }
imputar_knn <- function(d, vars, k) {                       # imputação KNN (VIM::kNN)
  cand <- c("coord_x","coord_y","coord_x_utm","coord_y_utm","altitude","slope","cti",
            "hand","convergence","roughness","spi","elev_stdev","northness","eastness")
  don  <- intersect(cand, names(d))
  don  <- don[vapply(don, function(v) !anyNA(d[[v]]), logical(1))]   # doadores: variáveis sem faltantes
  sub  <- d[, unique(c(vars, don)), with = FALSE]
  for (v in intersect(categoricas, names(sub))) sub[, (v) := as.factor(get(v))]
  imp  <- VIM::kNN(sub, variable = vars, dist_var = don, k = k, imp_var = FALSE)
  setDT(imp)
  for (v in vars) d[, (v) := imp[[v]]]
  d
}
com_na <- preditores[vapply(preditores, function(v) anyNA(perfil[[v]]), logical(1))]
na_relatorio <- data.table(variavel = com_na,
                           n_na    = vapply(com_na, function(v) sum(is.na(perfil[[v]])), integer(1)),
                           prop_na = vapply(com_na, function(v) mean(is.na(perfil[[v]])), numeric(1)))
# O bloco SoilGrids falta inteiro nos mesmos perfis, por isso recebe um único
# indicador (30 indicadores idênticos seriam redundantes); as demais variáveis têm um indicador cada.
na_sg <- intersect(com_na, soilgrids)
if (length(na_sg))
  perfil[, flag_na_soilgrids := as.integer(rowSums(is.na(.SD)) > 0), .SDcols = na_sg]
for (v in setdiff(com_na, soilgrids)) perfil[, (paste0("flag_na_", v)) := as.integer(is.na(get(v)))]
kv("Perfis com bloco SoilGrids imputado", if (length(na_sg))
   sprintf("%d (%s)", sum(perfil$flag_na_soilgrids), pct(mean(perfil$flag_na_soilgrids))) else 0)

if (IMPUTACAO == "knn") {
  kv("Metodo de imputacao", sprintf("KNN (k=%d)", K_KNN))
  perfil <- imputar_knn(perfil, com_na, K_KNN)
} else {
  kv("Metodo de imputacao", "mediana/moda")
  for (v in com_na) {
    if (v %in% categoricas) perfil[is.na(get(v)), (v) := moda(perfil[[v]])]
    else                    perfil[is.na(get(v)), (v) := median(perfil[[v]], na.rm = TRUE)]
  }
}
stopifnot(!anyNA(perfil[, ..com_na]))
subsecao("Faltantes imputados (top 15)")
print(na_relatorio[order(-prop_na)][1:min(15,.N)])
fwrite(na_relatorio[order(-prop_na)], file.path(dir_tab, "02_faltantes_imputados.csv"))

# --- 6b. Covariáveis cumulativas do SoilGrids até L ------------------------
# Calculadas depois da imputação, a partir dos 30 SoilGrids já completos.
# Fórmulas e unidades em R/cumulativas.R (mesma função usada no 03b).
subsecao("6b. Cumulativas SoilGrids ate L")
cumulativas <- calc_cumulativas(perfil, LIMITES)
for (L in LIMITES) {
  nm <- cumulativas[[as.character(L)]]
  stopifnot(!anyNA(perfil[, ..nm]))
  kv(sprintf("L = %d cm", L), paste(nm, collapse = ", "))
  kv("  COS SoilGrids x alvo observado (Spearman)",
     round(cor(perfil[[nm[1]]], perfil[[paste0("alvo_", L)]], method = "spearman",
               use = "complete.obs"), 3))
}
fwrite(perfil[, lapply(.SD, function(x) round(quantile(x, c(0, .05, .5, .95, 1)), 1)),
              .SDcols = unlist(cumulativas)][, q := c("min", "p05", "p50", "p95", "max")],
       file.path(dir_tab, "02_cumulativas_soilgrids.csv"))
meta <- readRDS(file.path(dir_proc, "meta_preditores.rds"))
meta$cumulativas <- cumulativas
saveRDS(meta, file.path(dir_proc, "meta_preditores.rds"))

# Fatores
for (v in categoricas) if (v %in% names(perfil)) perfil[, (v) := as.factor(get(v))]

# --- 7. Dobras da validação cruzada espacial ---------------------------------
secao("7. Dobras de CV espacial (por dataset_id)")
# Cada conjunto de dados (dataset_id) vai inteiro para uma única dobra; as dobras são
# equilibradas pelo número de perfis (alocação gulosa, do maior para o menor conjunto)
ds <- perfil[, .N, by = dataset_id][order(-N)]
ds[, fold := 0L]; carga <- integer(K_FOLDS)
for (i in seq_len(nrow(ds))) { f <- which.min(carga); ds$fold[i] <- f; carga[f] <- carga[f] + ds$N[i] }
perfil <- merge(perfil, ds[, .(dataset_id, fold)], by = "dataset_id", all.x = TRUE)
subsecao("Perfis por dobra")
print(perfil[, .N, by = fold][order(fold)])
saveRDS(perfil[, .(id, dataset_id, fold)], file.path(dir_proc, "dobras_espaciais.rds"))

# --- 8. Tabela por camada (modelo de profundidade variável, GAM) -------------
secao("8. Tabela camada-nivel (modelagem de profundidade variavel)")
# Os preditores são covariáveis do local (constantes no perfil). A tabela de camadas
# herda os valores já imputados na tabela de perfis, para que todas as camadas de um
# perfil tenham os mesmos valores e a imputação não seja refeita no nível da camada.
cols_base <- c("id","dataset_id","profund_inf","soc_stock_gm2_cum_qmap")
camada <- dt[id %in% perfil$id, ..cols_base]
camada <- merge(camada, perfil[, c("id","fold", preditores, unlist(cumulativas)), with = FALSE],
                by = "id", all.x = TRUE)
for (v in categoricas) if (v %in% names(camada)) camada[, (v) := as.factor(get(v))]
stopifnot(!anyNA(camada[, ..preditores]))
kv("Camadas x colunas", sprintf("%d x %d", nrow(camada), ncol(camada)))

# --- 9. Gravação -------------------------------------------------------------
secao("9. Salvar datasets processados")
saveRDS(perfil, file.path(dir_proc, "perfil_sobrevivencia.rds"))
saveRDS(camada, file.path(dir_proc, "camada_profvar.rds"))
kv("perfil_sobrevivencia.rds (linhas)", nrow(perfil))
kv("camada_profvar.rds (linhas)", nrow(camada))
cat("\n  Pronto. Revisar decisoes D1-D4 no cabecalho apos inspecionar as saidas.\n\n")
