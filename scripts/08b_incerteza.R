# =============================================================================
# 08b_incerteza.R  —  Incerteza do modelo final (IPC-RF): intervalos de predição por QRF
# Autor: Felipe Brun Vergani (2026)
# TCC: Aprendizado de Máquina na Modelagem de Dados Censurados (estoque de COS)
# -----------------------------------------------------------------------------
# Calcula intervalos de predição (IP) do modelo final, o IPC-RF, por floresta
# de regressão quantílica (QRF) ponderada pelos pesos IPCW.
#
# A QRF (Meinshausen, 2006) não guarda apenas a média de cada folha: usa os
# "pesos da floresta" alfa_i(x) = (1/B) * soma_b c_bi * 1{i na folha de x} /
# soma_j c_bj * 1{j na folha de x}, em que c_bi é o número de vezes que o
# perfil i foi sorteado no bootstrap da árvore b. A distribuição condicional é
# F(y | x) = soma_i alfa_i(x) * 1{y_i <= y}, e os quantis são obtidos dela.
# No IPC-RF, o bootstrap do ranger sorteia os perfis com probabilidade
# proporcional ao peso IPCW (case.weights). Com as contagens c_bi do próprio
# IPC-RF, os pesos IPCW entram na distribuição, e a média de F(y | x) é igual à
# predição pontual do IPC-RF (conferência registrada na seção 3 do log).
# A opção quantreg = TRUE do ranger não usa as contagens do bootstrap (todas as
# observações da folha têm o mesmo peso) e perderia os pesos IPCW; por isso os
# pesos da floresta são calculados diretamente.
# Como referência, o mesmo procedimento é aplicado sem pesos (RF casos
# completos), para mostrar o efeito da ponderação sobre os intervalos.
#
# Demais definições iguais às do 05: conjunto ampliado, mesmas dobras espaciais,
# 500 árvores, mtry = p/3, G-hat de Kaplan-Meier com valor mínimo de 0,05 e
# pesos truncados no p99, tudo estimado apenas com o treino de cada dobra.
# Avaliação (validação cruzada espacial):
#   - perfis completos: cobertura (PICP) dos IP de 50, 80, 90 e 95%, que deve
#     ser igual ao nível nominal, e largura média e mediana dos IP;
#   - perfis censurados: como o estoque real é maior ou igual ao observado, um
#     IP com limite superior abaixo do observado certamente não contém o valor real;
#   - IP de 90% por grupo de bioma.
# Entradas: data/processed/perfil_sobrevivencia.rds, meta_preditores.rds, ambiente.rds
# Saídas:   outputs/tabelas/08b_incerteza_pred.csv      quantis por perfil
#           outputs/tabelas/08b_cobertura.csv           PICP e largura por nível
#           outputs/tabelas/08b_cobertura_biomas.csv    IP de 90% por bioma
#           outputs/figuras/08b_calibracao_ip.png, 08b_ip_perfis.png
#           outputs/logs/08b_incerteza.log
# =============================================================================

# --- 0. Preparação -----------------------------------------------------------
pacotes <- c("here", "data.table", "survival", "ranger", "matrixStats", "ggplot2")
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
here::i_am("scripts/08b_incerteza.R")
library(here); library(data.table); library(ggplot2)
source(here("R", "tema_figuras.R"))
source(here("R", "log.R"))
iniciar_log("08b_incerteza")   # copia a saída do Console em outputs/logs/08b_incerteza.log

dir_tab <- here("outputs", "tabelas"); dir_fig <- here("outputs", "figuras")
dir.create(dir_tab, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_fig, showWarnings = FALSE, recursive = TRUE)
.linha   <- function(ch = "=", n = 78) cat(strrep(ch, n), "\n", sep = "")
secao    <- function(txt) { cat("\n"); .linha("="); cat("  ", toupper(txt), "\n", sep = ""); .linha("=") }
kv       <- function(k, v) cat(sprintf("  %-46s %s\n", paste0(k, ":"), v))
options(width = 200)

# --- Configuração (igual à do 05) --------------------------------------------
set.seed(2026)
LIMITES   <- c(30, 100)
CONJUNTO  <- "ampliado"            # conjunto de covariáveis do modelo final
MODELOS   <- c("IPC-RF", "RF casos completos")
NTREE     <- 500
G_FLOOR   <- 0.05
W_TRUNC_Q <- 0.99
NIVEIS    <- c(0.50, 0.80, 0.90, 0.95)                      # níveis dos intervalos de predição
PROBS     <- sort(unique(c(0.5, (1 - NIVEIS) / 2, 1 - (1 - NIVEIS) / 2)))
nome_q    <- function(p) sprintf("q%03d", round(1000 * p))  # nome da coluna do quantil (0.05 -> "q050")
amb_rds <- here("data", "processed", "ambiente.rds")
N_CORES <- if (file.exists(amb_rds)) readRDS(amb_rds)$N_CORES else
             max(1L, parallel::detectCores() - 1L)

# Grupo de bioma, igual ao do 01 e do 07
grupo_bioma <- function(b) {
  b <- as.character(b)
  fifelse(grepl("Amaz", b, useBytes = TRUE), "Amazônia",
  fifelse(grepl("Cerrado|Pantanal", b, useBytes = TRUE), "Cerrado + Pantanal",
  fifelse(grepl("Mata Atl|Pampa", b, useBytes = TRUE), "Mata Atlântica + Pampa",
  fifelse(grepl("Caatinga", b, useBytes = TRUE), "Caatinga", NA_character_))))
}

# --- 1. Dados ----------------------------------------------------------------
secao("1. Carregar dados")
perfil <- readRDS(here("data", "processed", "perfil_sobrevivencia.rds"))
meta   <- readRDS(here("data", "processed", "meta_preditores.rds"))
stopifnot(!is.null(meta$cumulativas))
flags_todas <- grep("^flag_na_", names(perfil), value = TRUE)
covariaveis <- function(L) c(meta$preditores, meta$cumulativas[[as.character(L)]], flags_todas)
kv("Perfis", nrow(perfil)); kv("Conjunto", CONJUNTO); kv("Nucleos (N_CORES)", N_CORES)
kv("Niveis dos IP", paste0(100 * NIVEIS, "%", collapse = ", "))

# --- 2. Funções --------------------------------------------------------------
# Pesos IPCW do treino (iguais aos do 05): w = 1 / G-hat(Y-), com valor mínimo e truncamento
pesos_ipcw <- function(tempo, evento) {
  km  <- survival::survfit(survival::Surv(tempo, 1 - evento) ~ 1)
  comp <- evento == 1
  idx <- findInterval(tempo[comp], km$time, left.open = TRUE)
  g   <- ifelse(idx == 0, 1, km$surv[pmax(idx, 1)])
  w   <- 1 / pmax(g, G_FLOOR)
  pmin(w, stats::quantile(w, W_TRUNC_Q))
}

# Pesos da floresta (Meinshausen, 2006) com as contagens do bootstrap:
#   W[j, i] = peso do perfil de treino i na distribuição do perfil de teste j
pesos_floresta <- function(m, x_tr, x_te) {
  B     <- m$num.trees
  no_tr <- predict(m, x_tr, type = "terminalNodes", num.threads = N_CORES)$predictions
  no_te <- predict(m, x_te, type = "terminalNodes", num.threads = N_CORES)$predictions
  W  <- matrix(0, nrow(x_te), nrow(x_tr))
  te <- seq_len(nrow(x_te))
  for (b in seq_len(B)) {
    cb <- m$inbag.counts[[b]]; i <- which(cb > 0)
    tr_b <- data.table(no = no_tr[i, b], i = i, c = cb[i])
    tr_b[, v := c / sum(c), by = no]                     # fração de cada perfil na folha
    par <- tr_b[data.table(no = no_te[, b], j = te), on = "no",
                nomatch = NULL, allow.cartesian = TRUE]
    ij <- cbind(par$j, par$i)
    W[ij] <- W[ij] + par$v
  }
  W / B
}

# Quantis ponderados: para cada linha de W, o menor y com F(y) >= p
quantis_pond <- function(W, y, probs) {
  o   <- order(y); ys <- y[o]
  cum <- matrixStats::rowCumsums(W[, o, drop = FALSE])
  tot <- cum[, ncol(cum)]
  q <- vapply(probs, function(p) ys[pmin(rowSums(cum < p * tot - 1e-12) + 1L, length(ys))],
              numeric(nrow(W)))
  q <- matrix(q, nrow = nrow(W)); colnames(q) <- nome_q(probs); q
}

# --- 3. Validação cruzada espacial: ajuste e quantis por dobra --------------
predicoes <- list(); checagem <- list()
t_inicio <- Sys.time()
for (L in LIMITES) {
  secao(sprintf("Limite %d cm", L))
  alvo_col <- paste0("alvo_", L)
  dat    <- perfil[is.finite(get(alvo_col))]
  tempo  <- dat[[alvo_col]]
  evento <- as.integer(dat$tempo_espessura >= L | dat$evento_rock == 1)
  feats  <- covariaveis(L)
  X      <- as.data.frame(dat[, ..feats])
  kv("Perfis", nrow(dat)); kv("Completos", sum(evento)); kv("Covariaveis", length(feats))

  for (mod in MODELOS) {
    t0 <- Sys.time()
    Q <- matrix(NA_real_, nrow(dat), length(PROBS), dimnames = list(NULL, nome_q(PROBS)))
    pred <- pred_fw <- rep(NA_real_, nrow(dat))
    for (f in sort(unique(dat$fold))) {
      tr <- which(dat$fold != f & evento == 1)          # ajuste apenas com os perfis completos
      te <- which(dat$fold == f)                         # predição para todos os perfis da dobra
      w  <- if (mod == "IPC-RF") pesos_ipcw(tempo[dat$fold != f], evento[dat$fold != f]) else NULL
      m  <- ranger::ranger(x = X[tr, , drop = FALSE], y = tempo[tr],
                           num.trees = NTREE, mtry = max(1L, floor(length(feats) / 3)),
                           case.weights = w, keep.inbag = TRUE,
                           num.threads = N_CORES, respect.unordered.factors = "order",
                           seed = 2026)
      W  <- pesos_floresta(m, X[tr, , drop = FALSE], X[te, , drop = FALSE])
      pred[te]    <- predict(m, X[te, , drop = FALSE], num.threads = N_CORES)$predictions
      pred_fw[te] <- drop(W %*% tempo[tr])                # média da distribuição
      Q[te, ]     <- quantis_pond(W, tempo[tr], PROBS)
      rm(W, m); invisible(gc(verbose = FALSE))
      cat(sprintf("  %-20s dobra %2d  (%d treino, %d teste)\n", mod, f, length(tr), length(te)))
    }
    dif <- max(abs(pred - pred_fw) / pmax(abs(pred), 1))
    checagem[[length(checagem) + 1]] <- data.table(modelo = mod, limite = L, max_dif_relativa = dif)
    kv(sprintf("%s: media da QRF = predicao (dif. max.)", mod), sprintf("%.2e", dif))
    kv(sprintf("%s: tempo", mod), sprintf("%.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    predicoes[[length(predicoes) + 1]] <- data.table(
      modelo = mod, limite = L, id = dat$id, fold = dat$fold, bioma = dat$bioma,
      evento = evento, obs = tempo, pred = pred, Q)
  }
}
pr <- rbindlist(predicoes)
pr[, grupo := grupo_bioma(bioma)]
fwrite(pr, file.path(dir_tab, "08b_incerteza_pred.csv"))

secao("Checagem: media da distribuicao da QRF x predicao pontual")
print(rbindlist(checagem))
cat("  Diferenca ~0 => os IP sao da MESMA floresta da predicao (pesos IPCW incluidos).\n")

# --- 4. Cobertura e largura --------------------------------------------------
secao("Cobertura (PICP) e largura dos IP")
cob <- rbindlist(lapply(NIVEIS, function(a) {
  lo <- nome_q((1 - a) / 2); hi <- nome_q(1 - (1 - a) / 2)
  pr[, {
    larg <- get(hi) - get(lo); uc <- evento == 1; ce <- evento == 0
    .(nivel = a, n_completos = sum(uc), n_censurados = sum(ce),
      picp_completos     = mean(obs[uc] >= get(lo)[uc] & obs[uc] <= get(hi)[uc]),
      largura_media      = mean(larg[uc]),
      largura_mediana    = median(larg[uc]),
      largura_rel_mediana = median((larg / pmax(pred, 1))[uc]),
      abaixo_completos   = mean(obs[uc] < get(lo)[uc]),     # valor real abaixo do intervalo
      acima_completos    = mean(obs[uc] > get(hi)[uc]),     # valor real acima do intervalo
      ip_abaixo_obs_censurados = mean(get(hi)[ce] < obs[ce]))  # limite superior abaixo do observado: o intervalo certamente não contém o valor real
  }, by = .(modelo, limite)]
}))
print(cob[, .(modelo, limite, nivel, picp = round(picp_completos, 3),
              larg_media = round(largura_media), larg_mediana = round(largura_mediana),
              larg_rel = round(largura_rel_mediana, 2), abaixo = round(abaixo_completos, 3),
              acima = round(acima_completos, 3), cens_ip_abaixo = round(ip_abaixo_obs_censurados, 3))])
fwrite(cob, file.path(dir_tab, "08b_cobertura.csv"))
cat("  picp: cobertura nos completos (ideal = nivel). abaixo/acima: real fora do IP.\n")
cat("  cens_ip_abaixo: censurados com o limite superior do IP abaixo do estoque ja observado.\n")

secao("IP de 90 % por grupo de bioma")
bio <- pr[!is.na(grupo), {
  uc <- evento == 1
  .(n_completos = sum(uc), censura_pct = round(100 * mean(evento == 0), 1),
    picp90 = mean(obs[uc] >= q050[uc] & obs[uc] <= q950[uc]),
    largura90_mediana = median((q950 - q050)[uc]),
    ip_abaixo_obs_censurados = mean((q950 < obs)[!uc]))
}, by = .(modelo, limite, grupo)]
print(bio[order(modelo, limite, grupo), .(modelo, limite, grupo, n_completos, censura_pct,
          picp90 = round(picp90, 3), larg90 = round(largura90_mediana), cens_ip_abaixo = round(ip_abaixo_obs_censurados, 3))])
fwrite(bio, file.path(dir_tab, "08b_cobertura_biomas.csv"))

# --- 5. Figuras --------------------------------------------------------------
secao("Figuras")
rot_lim <- function(L) factor(sprintf("0–%s cm", L), levels = c("0–30 cm", "0–100 cm"))

# (a) Calibração: cobertura observada × nível nominal
dc <- copy(cob)[, `:=`(lim = rot_lim(limite), modelo = factor(modelo, levels = MODELOS))]
g1 <- ggplot(dc, aes(nivel, picp_completos, colour = modelo)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.4, colour = "grey40") +
  geom_line(linewidth = 0.6) + geom_point(size = 1.8) +
  facet_wrap(~ lim) + coord_equal(xlim = c(0.45, 1), ylim = c(0.45, 1)) +
  scale_colour_manual(values = CORES_MODELO[MODELOS]) +
  scale_x_continuous(labels = pct_br(accuracy = 1), breaks = NIVEIS) +
  scale_y_continuous(labels = pct_br(accuracy = 1)) +
  labs(x = "Nível nominal do intervalo de predição", y = "Cobertura nos perfis completos",
       colour = NULL) + theme_tcc()
salvar_figura(g1, "08b_calibracao_ip.png", altura_cm = 9, pasta = dir_fig)

# (b) Intervalo de 90% do IPC-RF em uma amostra de perfis completos, ordenados pela predição
set.seed(2026)
da <- pr[modelo == "IPC-RF" & evento == 1][, .SD[sample(.N, min(.N, 150))], by = limite]
da[, `:=`(lim = rot_lim(limite), ordem = frank(pred, ties.method = "first")), by = limite]
da[, situacao := factor(fifelse(obs >= q050 & obs <= q950, "Dentro do IP", "Fora do IP"),
                        levels = c("Dentro do IP", "Fora do IP"))]
g2 <- ggplot(da, aes(ordem)) +
  geom_linerange(aes(ymin = pmax(q050, 1), ymax = q950), colour = "grey70", linewidth = 0.4) +
  geom_point(aes(y = pmax(pred, 1)), colour = CORES_MODELO[["IPC-RF"]], size = 0.9) +
  geom_point(aes(y = pmax(obs, 1), shape = situacao), size = 1, colour = "black") +
  facet_wrap(~ lim, scales = "free") +
  scale_y_log10(labels = num_br()) +
  scale_shape_manual(values = c("Dentro do IP" = 1, "Fora do IP" = 4)) +
  labs(x = "Perfis completos (ordenados pela predição)", y = "Estoque de COS (g/m²)",
       shape = "Observado") + theme_tcc() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
salvar_figura(g2, "08b_ip_perfis.png", altura_cm = 9, pasta = dir_fig)

kv("Tempo total do script", sprintf("%.1f min", as.numeric(difftime(Sys.time(), t_inicio, units = "mins"))))
finalizar_log()
