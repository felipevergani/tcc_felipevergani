# =============================================================================
# 03b_sensibilidade.R  —  Sensibilidade do RF de referência: imputação e hiperparâmetros
# Autor: Felipe Brun Vergani (2026)
# TCC: Aprendizado de Máquina na Modelagem de Dados Censurados (estoque de COS)
# -----------------------------------------------------------------------------
# Avalia duas questões com as mesmas dobras espaciais:
#   (A) se o método de imputação (mediana, KNN ou missForest) altera o RMSE, o
#       CCC e o viés do RF de referência (RF fixo, igual ao do 03);
#   (B) se mudar os hiperparâmetros do ranger altera o desempenho, variando um
#       parâmetro de cada vez, com a imputação fixa (KNN, k = 5).
# Entradas: data/processed/perfil_pre_imputacao.rds  (perfis com faltantes)
#           data/processed/meta_preditores.rds       (preditores, categóricas, cumulativas)
#           data/processed/dobras_espaciais.rds      (perfil -> dobra)
#           data/processed/ambiente.rds              (N_CORES)
# Saídas:   outputs/tabelas/03b_sensibilidade.csv
#           outputs/tabelas/03b_amplitude.csv        (variação do RMSE e do CCC)
#           outputs/figuras/03b_sensib_imputacao.png
#           outputs/figuras/03b_sensib_hiperparam.png
# -----------------------------------------------------------------------------
# Definições:
#  - Covariáveis do conjunto ampliado do 03 (84 + 5 cumulativas do limite +
#    indicadores de faltante). As cumulativas são recalculadas para cada método
#    de imputação (R/cumulativas.R), pois dependem dos valores imputados do SoilGrids.
#  - Indicadores de faltante e variáveis de distância do KNN iguais aos do 02.
#  - Métricas apenas nos perfis completos, em escala bruta.
#  - A combinação "knn_k5" com a configuração "base" reproduz o RF do 03 e
#    serve de conferência.
#  - A imputação é feita sobre todos os perfis, usando apenas covariáveis (sem o
#    alvo), uma única vez.
#  - É uma análise de sensibilidade, e não de seleção: nenhuma configuração é
#    escolhida a partir destes resultados.
# =============================================================================

# --- 0. Preparação -----------------------------------------------------------
pacotes <- c("here", "data.table", "ranger", "VIM", "missRanger", "ggplot2")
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
here::i_am("scripts/03b_sensibilidade.R")
library(here); library(data.table); library(ranger); library(ggplot2)

source(here("R", "metricas.R"))
source(here("R", "cumulativas.R"))
source(here("R", "tema_figuras.R"))

dir_tab <- here("outputs", "tabelas"); dir_fig <- here("outputs", "figuras")
dir.create(dir_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_fig, showWarnings = FALSE, recursive = TRUE)

.linha   <- function(ch = "=", n = 78) cat(strrep(ch, n), "\n", sep = "")
secao    <- function(txt) { cat("\n"); .linha("="); cat("  ", toupper(txt), "\n", sep = ""); .linha("=") }
subsecao <- function(txt) cat("\n-- ", txt, " ", strrep("-", max(0, 70 - nchar(txt))), "\n", sep = "")
kv       <- function(k, v) cat(sprintf("  %-46s %s\n", paste0(k, ":"), v))

# --- Configuração -------------------------------------------------------------
set.seed(2026)
LIMITES          <- c(30, 100)
IMP_FIXA         <- "knn_k5"   # imputação usada nos modelos (02), fixa no experimento B
RODAR_A          <- TRUE       # executa o experimento A (imputação)
RODAR_B          <- TRUE       # executa o experimento B (hiperparâmetros)
RODAR_MISSFOREST <- TRUE       # inclui o missForest, o método mais lento
amb_rds <- here("data", "processed", "ambiente.rds")
N_CORES <- if (file.exists(amb_rds)) readRDS(amb_rds)$N_CORES else
             max(1L, parallel::detectCores() - 1L)

# --- 1. Leitura dos dados ----------------------------------------------------
secao("1. Carregar dados pre-imputacao + dobras")
pre    <- readRDS(here("data", "processed", "perfil_pre_imputacao.rds"))
meta   <- readRDS(here("data", "processed", "meta_preditores.rds"))
dobras <- readRDS(here("data", "processed", "dobras_espaciais.rds"))
stopifnot(!is.null(meta$cumulativas), !is.null(meta$soilgrids))   # confere se o 02_preprocess.R gerou os metadados do SoilGrids e das cumulativas

preditores  <- meta$preditores
categoricas <- meta$categoricas
pre <- merge(pre, dobras[, .(id, fold)], by = "id", all.x = TRUE)
stopifnot(!anyNA(pre$fold))
kv("Perfis", nrow(pre)); kv("Preditores (sem cumulativas)", length(preditores))
kv("Dobras", uniqueN(pre$fold)); kv("Nucleos (N_CORES)", N_CORES)

# Indicadores de faltante iguais aos do 02: um para o bloco SoilGrids e um por variável
com_na <- preditores[vapply(preditores, function(v) anyNA(pre[[v]]), logical(1))]
na_sg  <- intersect(com_na, meta$soilgrids)
template <- copy(pre)
if (length(na_sg))
  template[, flag_na_soilgrids := as.integer(rowSums(is.na(.SD)) > 0), .SDcols = na_sg]
for (v in setdiff(com_na, meta$soilgrids))
  template[, (paste0("flag_na_", v)) := as.integer(is.na(get(v)))]
flag_cols <- grep("^flag_na_", names(template), value = TRUE)
feats_L <- function(L) c(preditores, meta$cumulativas[[as.character(L)]], flag_cols)
kv("Preditores com NA", length(com_na)); kv("Flags de NA", length(flag_cols))
kv("Covariaveis por modelo (30 cm)", length(feats_L(30)))

# --- 2. Funções de imputação (sobre todos os perfis) ------------------------
secao("2. Definir imputadores")
moda <- function(x){ ux <- unique(x[!is.na(x)]); ux[which.max(tabulate(match(x, ux)))] }

impute_mediana <- function() {
  out <- copy(pre[, ..preditores])
  for (v in com_na) {
    if (v %in% categoricas) out[is.na(get(v)), (v) := moda(pre[[v]])]
    else                    out[is.na(get(v)), (v) := median(pre[[v]], na.rm = TRUE)]
  }
  out
}

# Mesmas variáveis de distância do 02 (coordenadas e terreno sem nenhum faltante)
doadores <- intersect(c("coord_x","coord_y","coord_x_utm","coord_y_utm","altitude","slope","cti",
                        "hand","convergence","roughness","spi","elev_stdev","northness","eastness"),
                      names(pre))
doadores <- doadores[vapply(doadores, function(v) !anyNA(pre[[v]]), logical(1))]
kv("Doadores de distancia (KNN)", paste(doadores, collapse = ", "))

impute_knn <- function(k) {
  sub <- pre[, unique(c(com_na, doadores)), with = FALSE]
  for (v in intersect(categoricas, names(sub))) sub[, (v) := as.factor(get(v))]
  imp <- VIM::kNN(sub, variable = com_na, dist_var = doadores, k = k, imp_var = FALSE)
  setDT(imp)
  out <- copy(pre[, ..preditores])
  for (v in com_na) out[, (v) := imp[[v]]]
  out
}

impute_missforest <- function(num.trees, pmm.k) {
  sub <- copy(pre[, ..preditores])
  for (v in categoricas) if (v %in% names(sub)) sub[, (v) := as.factor(get(v))]
  out <- missRanger::missRanger(sub, num.trees = num.trees, pmm.k = pmm.k,
                                seed = 2026, verbose = 0, num.threads = N_CORES)
  setDT(out)
  out
}

imp_specs <- list(
  list(nome = "mediana", tipo = "mediana"),
  list(nome = "knn_k5",  tipo = "knn", k = 5),
  list(nome = "knn_k10", tipo = "knn", k = 10)
)
if (RODAR_MISSFOREST) imp_specs <- c(imp_specs, list(
  list(nome = "missforest", tipo = "missforest", num.trees = 100, pmm.k = 5)))

imp_cache <- new.env(parent = emptyenv())
get_imp <- function(spec) {
  if (!is.null(imp_cache[[spec$nome]])) return(imp_cache[[spec$nome]])
  t0 <- Sys.time()
  imp <- switch(spec$tipo,
    mediana    = impute_mediana(),
    knn        = impute_knn(spec$k),
    missforest = impute_missforest(spec$num.trees, spec$pmm.k))
  kv(sprintf("Imputado '%s'", spec$nome),
     sprintf("%.1f s", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  imp_cache[[spec$nome]] <- imp
  imp
}

# Tabela de modelagem: estrutura de sobrevivência + valores imputados + cumulativas recalculadas
montar_dat <- function(imp) {
  d <- copy(template)
  for (v in preditores) d[, (v) := imp[[v]]]
  for (v in categoricas) if (v %in% names(d)) d[, (v) := as.factor(get(v))]
  calc_cumulativas(d, LIMITES)
  stopifnot(!anyNA(d[, unique(c(feats_L(30), feats_L(100))), with = FALSE]))
  d
}

# --- 3. Validação cruzada espacial com ranger (hiperparâmetros configuráveis) -
secao("3. Definir CV espacial + grade de hiperparametros")
resolver_mtry <- function(m, p) {
  if (identical(m, "sqrt")) return(max(1L, floor(sqrt(p))))
  if (identical(m, "p3"))   return(max(1L, floor(p / 3)))
  if (identical(m, "p2"))   return(max(1L, floor(p / 2)))
  as.integer(m)
}

cv_ranger <- function(dat, y, feats, folds, hp) {
  pred <- rep(NA_real_, nrow(dat))
  mtry <- resolver_mtry(hp$mtry, length(feats))
  for (f in sort(unique(folds))) {
    tr <- folds != f; te <- folds == f
    m <- ranger(x = dat[tr, ..feats], y = y[tr],
                num.trees = hp$num.trees, mtry = mtry,
                min.node.size = hp$min.node.size, splitrule = hp$splitrule,
                respect.unordered.factors = "order",
                num.threads = N_CORES, seed = 2026)
    pred[te] <- predict(m, dat[te, ..feats], num.threads = N_CORES)$predictions
  }
  pred
}

# Uma execução (um limite) gera uma linha de métricas nos perfis completos
run_config <- function(dat, L, hp) {
  alvo_col <- paste0("alvo_", L)
  d  <- dat[is.finite(get(alvo_col))]                        # descarta perfis sem alvo no limite (caso de 30 cm)
  y  <- d[[alvo_col]]
  uc <- d$tempo_espessura >= L | d$evento_rock == 1           # perfil completo (mesma regra do 03)
  p  <- cv_ranger(d, y, feats_L(L), d$fold, hp)
  m  <- metricas_resumo(y[uc], p[uc])
  data.table(limite = L, n = m$n, rmse = m$rmse, mae = m$mae, ccc = m$ccc,
             vies = m$vies, r2 = m$r2)
}

# "base" = RF do 03 (500 árvores, mtry = p/3, min.node.size = 5); as demais
# configurações alteram um parâmetro de cada vez em relação a ela
hp_base <- list(nome = "Base (03)", num.trees = 500, mtry = "p3", min.node.size = 5,
                splitrule = "variance")
configs <- list(
  hp_base,
  modifyList(hp_base, list(nome = "1000 árvores",   num.trees = 1000)),
  modifyList(hp_base, list(nome = "mtry = √p", mtry = "sqrt")),
  modifyList(hp_base, list(nome = "mtry = p/2",     mtry = "p2")),
  modifyList(hp_base, list(nome = "Nó mínimo 10",   min.node.size = 10)),
  modifyList(hp_base, list(nome = "Nó mínimo 20",   min.node.size = 20)),
  modifyList(hp_base, list(nome = "Extratrees",     splitrule = "extratrees"))
)
n_aj <- (if (RODAR_A) length(imp_specs) else 0) + (if (RODAR_B) length(configs) - 1 else 0)
kv("Especificacoes de imputacao (exp. A)", length(imp_specs))
kv("Configuracoes de ranger (exp. B)", length(configs))
kv("Ajustes previstos (x 2 limites x 10 dobras)", n_aj * 2 * 10)
cat("  (no notebook: ~30 s por ajuste -> cerca de", round(n_aj * 2 * 10 * 33 / 60), "min)\n")
t_inicio <- Sys.time()

# --- 4. Experimento A: sensibilidade à imputação (ranger = base) -------------
resA <- data.table(); base_cache <- list()
if (RODAR_A) {
  secao("4. Experimento A - imputacao (RF = base do 03)")
  resA <- rbindlist(lapply(imp_specs, function(spec) {
    dat <- montar_dat(get_imp(spec))
    r <- rbindlist(lapply(LIMITES, function(L) run_config(dat, L, hp_base)))
    if (spec$nome == IMP_FIXA) base_cache$r <<- r             # guardado para reutilização no experimento B
    cbind(experimento = "imputacao", imputacao = spec$nome, config = hp_base$nome, r)
  }))
  subsecao("Resultado (experimento A)")
  print(resA[order(limite, rmse), .(imputacao, limite, rmse = round(rmse), ccc = round(ccc, 3),
                                    vies = round(vies))])
  cat("  Checagem: 'knn_k5' deve reproduzir o RF do 03 (ampliado, bruta).\n")
}

# --- 5. Experimento B: sensibilidade aos hiperparâmetros (imputação fixa) ----
resB <- data.table()
if (RODAR_B) {
  secao(sprintf("5. Experimento B - hiperparametros (imputacao = %s)", IMP_FIXA))
  spec_fixa <- Filter(function(s) s$nome == IMP_FIXA, imp_specs)[[1]]
  dat_fixa  <- montar_dat(get_imp(spec_fixa))
  resB <- rbindlist(lapply(configs, function(hp) {
    r <- if (hp$nome == hp_base$nome && !is.null(base_cache$r)) base_cache$r else
           rbindlist(lapply(LIMITES, function(L) run_config(dat_fixa, L, hp)))
    cbind(experimento = "hiperparam", imputacao = IMP_FIXA, config = hp$nome, r)
  }))
  subsecao("Resultado (experimento B)")
  print(resB[order(limite, rmse), .(config, limite, rmse = round(rmse), ccc = round(ccc, 3),
                                    vies = round(vies))])
}

# --- 6. Consolidação e gravação ----------------------------------------------
secao("6. Consolidar e salvar")
res <- rbindlist(list(resA, resB))
fwrite(res, file.path(dir_tab, "03b_sensibilidade.csv"))

subsecao("Amplitude do efeito por limite (para o texto)")
amp <- res[, .(rmse_min = round(min(rmse)), rmse_max = round(max(rmse)),
               amplitude_rmse_pct = round(100 * (max(rmse) - min(rmse)) / min(rmse), 1),
               ccc_min = round(min(ccc), 3), ccc_max = round(max(ccc), 3)),
           by = .(experimento, limite)]
print(amp[order(experimento, limite)])
fwrite(amp, file.path(dir_tab, "03b_amplitude.csv"))
cat("\n  Leitura: amplitude_rmse_pct pequena (< 2-3%) = o fator praticamente nao muda o\n",
    "  desempenho do RF; grande = vale investigar (e, p/ imputacao, re-testar dentro da dobra).\n")
kv("Tempo total do script", sprintf("%.1f min", as.numeric(difftime(Sys.time(), t_inicio, units = "mins"))))

# --- 7. Figuras --------------------------------------------------------------
secao("7. Figuras")
rot_lim <- function(L) factor(sprintf("0–%d cm", L), levels = sprintf("0–%d cm", LIMITES))
fig_sens <- function(d, eixo, rot_x) {
  d <- copy(d)[, lim := rot_lim(limite)]
  d[, ref := get(eixo) %in% c(IMP_FIXA, hp_base$nome)]
  ggplot(d, aes(reorder(get(eixo), rmse), rmse, fill = ref)) +
    geom_col(width = 0.65) +
    geom_text(aes(label = num_br(accuracy = 1)(rmse)), hjust = 1.1, colour = "white",
              size = 2.8, family = FONTE_FIG) +
    coord_flip() +
    facet_wrap(~ lim, scales = "free_x") +
    scale_fill_manual(values = c(`TRUE` = CORES_MODELO[["RSF"]], `FALSE` = "grey60"),
                      labels = c(`TRUE` = "Usado nos modelos", `FALSE` = "Alternativa"),
                      breaks = c("TRUE", "FALSE")) +
    scale_y_continuous(labels = num_br(), expand = expansion(mult = c(0, 0.02))) +
    labs(x = rot_x, y = "RMSE nos perfis completos (g/m²)", fill = NULL) +
    theme_tcc()
}
if (nrow(resA)) salvar_figura(fig_sens(resA, "imputacao", "Imputação"),
                              "03b_sensib_imputacao.png", altura_cm = 7, pasta = dir_fig)
if (nrow(resB)) salvar_figura(fig_sens(resB, "config", "Configuração do RF"),
                              "03b_sensib_hiperparam.png", altura_cm = 9, pasta = dir_fig)

secao("Sensibilidade concluida")
cat("  Ver 03b_sensibilidade.csv e 03b_amplitude.csv. Lembrar C1 (imputacao global =\n",
    "  triagem) e C2 (sensibilidade, NAO selecao de modelo final).\n\n")
