# =============================================================================
# 08_simulacao.R  —  Censura artificial sobre perfis reais
# Autor: Felipe Brun Vergani (2026)
# TCC: Aprendizado de Máquina na Modelagem de Dados Censurados (estoque de COS)
# -----------------------------------------------------------------------------
# Nos dados reais, as métricas só podem ser medidas nos perfis completos, o que
# não mostra se um método recupera o estoque dos perfis censurados. Nesta
# simulação o valor verdadeiro é conhecido em todos os perfis:
#   1. O conjunto de partida são os perfis completos no limite L (estoque de
#      0-L conhecido).
#   2. Uma fração desses perfis é censurada artificialmente: para cada perfil
#      escolhido, sorteia-se uma camada mais rasa que L e a coleta é tratada como
#      encerrada ali. O valor observado passa a ser o estoque real até essa
#      camada (evento = 0). Nenhum valor é inventado; apenas a censura é imposta.
#   3. Os 5 modelos do benchmark são ajustados com os dados censurados e
#      avaliados contra o valor verdadeiro em todos os perfis de teste, em
#      especial nos censurados.
# Cenários (12): limite (100, 30) × mecanismo × proporção de censura (20, 40, 60%)
#   aleatório   : a coleta termina ao acaso (censura não informativa)
#   informativo : a chance de ser censurado cresce com o estoque verdadeiro
#                 (perfis mais ricos ou mais profundos são interrompidos antes)
# Modelos (mesmos parâmetros do benchmark, conjunto ampliado):
#   RF                 ranger com o valor observado de todos (censurado tratado como exato)
#   RF casos completos ranger apenas com os não censurados
#   IPC-RF             ranger nos não censurados com pesos 1/G(Y-) (mínimo 0,05; p99)
#   RSF                rfsrc Surv(observado, evento), 500 árvores, mtry p/3,
#                      nodesize 15, log-rank; estoque = média restrita até o p95
#   GAM                bam no nível de camada; nos censurados entram apenas as
#                      camadas até o ponto de corte (igual ao 06)
# Usa as mesmas dobras espaciais. Os resultados são gravados após cada cenário,
# e os cenários concluídos são pulados em uma nova execução. O RSF domina o
# tempo total (cerca de 8 a 10 h).
# Entradas: data/processed/perfil_sobrevivencia.rds, camada_profvar.rds,
#           meta_preditores.rds, ambiente.rds
# Saídas:   outputs/tabelas/08_simulacao.csv; outputs/figuras/08_*.png;
#           outputs/logs/08_simulacao.log
# =============================================================================

# --- 0. Preparação -----------------------------------------------------------
pacotes <- c("here", "data.table", "survival", "ranger", "randomForestSRC", "mgcv", "ggplot2")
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
here::i_am("scripts/08_simulacao.R")
library(here); library(data.table); library(survival); library(ranger)
library(randomForestSRC); library(mgcv); library(ggplot2)
source(here("R", "metricas.R"))
source(here("R", "tema_figuras.R"))
source(here("R", "log.R"))
iniciar_log("08_simulacao")   # copia a saída do Console em outputs/logs/

dir_tab <- here("outputs", "tabelas"); dir_fig <- here("outputs", "figuras")
.linha <- function(ch = "=", n = 78) cat(strrep(ch, n), "\n", sep = "")
secao  <- function(txt) { cat("\n"); .linha("="); cat("  ", toupper(txt), "\n", sep = ""); .linha("=") }
kv     <- function(k, v) cat(sprintf("  %-46s %s\n", paste0(k, ":"), v))
options(width = 200)

# --- Configuração -------------------------------------------------------------
LIMITES    <- c(100, 30)                       # 100 cm é executado primeiro (mais rápido e mais censurado)
MECANISMOS <- c("informativo", "aleatorio")
CENS_RATES <- c(0.20, 0.40, 0.60)
MODELOS    <- c("RF", "RF casos completos", "IPC-RF", "RSF", "GAM")
RECOMECAR  <- FALSE                            # TRUE: apaga os resultados anteriores e refaz todos os cenários
NTREE <- 500; NODESIZE_RSF <- 15; G_FLOOR <- 0.05; W_TRUNC_Q <- 0.99; H_PCT <- 0.95
COVS_SUAVE <- c("altitude", "slope", "cti", "hand", "convergence", "roughness",
                "spi", "elev_stdev", "dev_magnitude", "northness", "eastness", "pcurv",
                "rockyIndex", "sandyIndex")    # igual ao 06
COVS_FATOR <- c("bioma_nome", "lulc")
amb_rds <- here("data", "processed", "ambiente.rds")
N_CORES <- if (file.exists(amb_rds)) readRDS(amb_rds)$N_CORES else
             max(1L, parallel::detectCores() - 1L)
options(rf.cores = N_CORES, mc.cores = 1)

# --- 1. Dados ----------------------------------------------------------------
secao("1. Carregar dados")
perfil <- readRDS(here("data", "processed", "perfil_sobrevivencia.rds"))
camada <- readRDS(here("data", "processed", "camada_profvar.rds"))
meta   <- readRDS(here("data", "processed", "meta_preditores.rds"))
stopifnot(!is.null(meta$cumulativas))
flags  <- grep("^flag_na_", names(perfil), value = TRUE)
cum100 <- meta$cumulativas[["100"]]
for (v in COVS_FATOR) {
  lv <- union(levels(as.factor(camada[[v]])), levels(as.factor(perfil[[v]])))
  camada[, (v) := factor(get(v), levels = lv)]; perfil[, (v) := factor(get(v), levels = lv)]
}
kv("Perfis", nrow(perfil)); kv("Camadas", nrow(camada)); kv("Nucleos", N_CORES)

# Fórmula do GAM = conjunto ampliado do 06
n_uni <- vapply(c(COVS_SUAVE, cum100), function(v) length(unique(camada[[v]])), integer(1))
sv <- names(n_uni)[n_uni >= 10]; lv_ <- names(n_uni)[n_uni < 10]
form_gam <- as.formula(paste0(
  "soc_stock_gm2_cum_qmap ~ s(profund_inf, k = 12) + s(coord_x_utm, coord_y_utm, k = 60) + ",
  paste(sprintf("s(%s)", sv), collapse = " + "),
  if (length(lv_)) paste0(" + ", paste(lv_, collapse = " + ")) else "",
  " + ", paste(COVS_FATOR, collapse = " + ")))

# --- 2. Funções --------------------------------------------------------------
rf_fit <- function(x, y, w = NULL) {
  ranger(x = x, y = y, num.trees = NTREE, mtry = max(1L, floor(ncol(x) / 3)), case.weights = w,
         num.threads = N_CORES, respect.unordered.factors = "order", seed = 2026)
}
pesos_ipcw <- function(obs, evento) {                    # pesos 1/G(Y-), como no 05
  km  <- survfit(Surv(obs, 1 - evento) ~ 1)
  comp <- evento == 1
  idx <- findInterval(obs[comp], km$time, left.open = TRUE)
  g   <- ifelse(idx == 0, 1, km$surv[pmax(idx, 1)])
  w   <- 1 / pmax(g, G_FLOOR); pmin(w, quantile(w, W_TRUNC_Q))
}
rmst <- function(S, tt, H) {                              # média restrita, como no 04
  o <- order(tt); tt <- tt[o]; S <- S[, o, drop = FALSE]
  sel <- tt <= H; tt <- tt[sel]; S <- S[, sel, drop = FALSE]
  K <- length(tt); if (K == 0) return(rep(H, nrow(S)))
  area <- rep(tt[1], nrow(S))
  if (K >= 2) area <- area + as.numeric(S[, 1:(K - 1), drop = FALSE] %*% diff(tt))
  as.numeric(area + S[, K] * max(0, H - tt[K]))
}

# Avaliação contra o valor verdadeiro: todos, apenas censurados e apenas não censurados
avaliar <- function(verdade, pred, obs, evento) {
  bloco <- function(sel, nome) {
    ok <- sel & is.finite(pred)
    m <- metricas_resumo(verdade[ok], pred[ok])
    data.table(grupo = nome, n = m$n, rmse = m$rmse, mae = m$mae, ccc = m$ccc, vies = m$vies,
               vies_rel_pct = 100 * m$vies / mean(verdade[ok]))
  }
  r <- rbind(bloco(rep(TRUE, length(pred)), "todos"), bloco(evento == 0, "censurados"),
             bloco(evento == 1, "nao censurados"))
  ce <- evento == 0 & is.finite(pred)
  r[, viol_lim_inf_pct := ifelse(grupo == "nao censurados", NA_real_, 100 * mean(pred[ce] < obs[ce]))]
  r
}

# --- 3. Laço dos cenários ---------------------------------------------------
arq <- file.path(dir_tab, "08_simulacao.csv")
if (RECOMECAR && file.exists(arq)) file.remove(arq)
res <- if (file.exists(arq)) fread(arq, encoding = "UTF-8") else data.table()
t_total <- Sys.time()

for (L in LIMITES) {
  feats <- c(meta$preditores, meta$cumulativas[[as.character(L)]], flags)
  compl <- (perfil$tempo_espessura >= L | perfil$evento_rock == 1) & is.finite(perfil[[paste0("alvo_", L)]])
  pool  <- perfil[compl]
  pool[, verdade := get(paste0("alvo_", L))]
  # Camadas mais rasas que L de cada perfil do conjunto (pontos de corte possíveis)
  cortes <- camada[id %in% pool$id & profund_inf < L, .(id, profund_inf, cum = soc_stock_gm2_cum_qmap)]
  candidatos <- unique(cortes$id)
  cam_pool <- camada[id %in% pool$id]
  secao(sprintf("Limite %d cm: %d perfis com verdade conhecida (%d podem ser censurados)",
                L, nrow(pool), length(candidatos)))

  for (mec in MECANISMOS) for (cr in CENS_RATES) {
    if (nrow(res) && any(res$limite == L & res$mecanismo == mec & res$censura_alvo == cr)) {
      kv(sprintf("Ja pronto: %d cm, %s, %.0f%%", L, mec, 100 * cr), "pulando"); next
    }
    secao(sprintf("Cenario: %d cm | %s | censura %.0f%%", L, mec, 100 * cr))
    set.seed(1000 + L + round(100 * cr) + (mec == "informativo") * 7)
    dat <- copy(pool[, c("id", "fold", "verdade", feats), with = FALSE])
    dat[, `:=`(obs = verdade, evento = 1L, corte = NA_real_)]
    elig <- which(dat$id %in% candidatos)
    ncen <- min(length(elig), round(cr * nrow(dat)))
    prob <- if (mec == "informativo") rank(dat$verdade[elig]) else NULL
    cen  <- elig[sample.int(length(elig), ncen, prob = prob)]
    corte_sorteado <- cortes[id %in% dat$id[cen], .SD[sample(.N, 1)], by = id]
    dat[cen, evento := 0L]
    dat[corte_sorteado, `:=`(obs = i.cum, corte = i.profund_inf), on = "id"]
    kv("Censura obtida", sprintf("%.1f%% (%d de %d)", 100 * mean(dat$evento == 0), ncen, nrow(dat)))
    # Camadas para o GAM: nos censurados, apenas até a profundidade do corte
    cam_sim <- merge(cam_pool, dat[, .(id, corte)], by = "id")
    cam_sim <- cam_sim[is.na(corte) | profund_inf <= corte]

    pred <- setNames(lapply(MODELOS, function(m) rep(NA_real_, nrow(dat))), MODELOS)
    tempos <- setNames(numeric(length(MODELOS)), MODELOS)
    for (f in sort(unique(dat$fold))) {
      tr <- dat$fold != f; te <- dat$fold == f
      X  <- function(sel) as.data.frame(dat[sel, ..feats])
      trc <- tr & dat$evento == 1
      t0 <- Sys.time()
      pred[["RF"]][te] <- predict(rf_fit(X(tr), dat$obs[tr]), X(te), num.threads = N_CORES)$predictions
      t1 <- Sys.time()
      pred[["RF casos completos"]][te] <- predict(rf_fit(X(trc), dat$obs[trc]), X(te),
                                                  num.threads = N_CORES)$predictions
      t2 <- Sys.time()
      w <- pesos_ipcw(dat$obs[tr], dat$evento[tr])
      pred[["IPC-RF"]][te] <- predict(rf_fit(X(trc), dat$obs[trc], w), X(te),
                                      num.threads = N_CORES)$predictions
      t3 <- Sys.time()
      xs <- data.frame(tempo = dat$obs[tr], evento = dat$evento[tr], X(tr), check.names = FALSE)
      fs <- as.formula(paste("Surv(tempo, evento) ~", paste0("`", feats, "`", collapse = " + ")))
      m_rsf <- rfsrc(fs, data = xs, ntree = NTREE, mtry = max(1L, floor(length(feats) / 3)),
                     nodesize = NODESIZE_RSF, splitrule = "logrank", importance = "none", seed = -2026)
      pr <- predict(m_rsf, newdata = X(te))
      pred[["RSF"]][te] <- rmst(pr$survival, pr$time.interest,
                                quantile(dat$obs[trc], H_PCT))
      rm(m_rsf, pr); invisible(gc())
      t4 <- Sys.time()
      m_gam <- bam(form_gam, data = as.data.frame(cam_sim[fold != f]), family = gaussian(),
                   discrete = TRUE, nthreads = N_CORES)
      nd <- as.data.frame(pool[match(dat$id[te], pool$id)]); nd$profund_inf <- L
      pred[["GAM"]][te] <- pmax(as.numeric(predict(m_gam, newdata = nd, type = "response")), 0)
      t5 <- Sys.time()
      tempos <- tempos + as.numeric(c(t1 - t0, t2 - t1, t3 - t2, t4 - t3, t5 - t4), units = "secs")
      cat(sprintf("    dobra %2d concluida (%.1f min no cenario)\n", f, sum(tempos) / 60))
    }
    r <- rbindlist(lapply(MODELOS, function(m)
      cbind(data.table(limite = L, mecanismo = mec, censura_alvo = cr,
                       censura_real = round(mean(dat$evento == 0), 3), modelo = m,
                       minutos_modelo = round(tempos[[m]] / 60, 1)),
            avaliar(dat$verdade, pred[[m]], dat$obs, dat$evento))))
    print(r[grupo == "censurados", .(modelo, rmse = round(rmse), ccc = round(ccc, 3),
                                     vies = round(vies), vies_rel_pct = round(vies_rel_pct, 1),
                                     viol_lim_inf_pct = round(viol_lim_inf_pct, 1), minutos_modelo)])
    res <- rbind(res, r, fill = TRUE)
    fwrite(res, arq)                                       # grava após cada cenário
  }
}

# --- 4. Resumo ---------------------------------------------------------------
secao("Resumo — perfis CENSURADOS artificialmente (verdade conhecida)")
res[, modelo := factor(modelo, levels = MODELOS)]
print(res[grupo == "censurados"][order(limite, mecanismo, censura_alvo, modelo),
          .(limite, mecanismo, censura = censura_alvo, modelo, rmse = round(rmse), ccc = round(ccc, 3),
            vies_rel_pct = round(vies_rel_pct, 1), viol_lim_inf_pct = round(viol_lim_inf_pct, 1))])
secao("Resumo — TODOS os perfis de teste")
print(res[grupo == "todos"][order(limite, mecanismo, censura_alvo, modelo),
          .(limite, mecanismo, censura = censura_alvo, modelo, rmse = round(rmse), ccc = round(ccc, 3),
            vies_rel_pct = round(vies_rel_pct, 1))])
cat("\n  Melhor modelo por cenario (perfis censurados):\n")
print(res[grupo == "censurados", .(menor_rmse = modelo[which.min(rmse)], maior_ccc = modelo[which.max(ccc)],
                                   menor_vies_abs = modelo[which.min(abs(vies))]),
          by = .(limite, mecanismo, censura_alvo)])
kv("Tempo desta rodada", sprintf("%.1f h", as.numeric(difftime(Sys.time(), t_total, units = "hours"))))

# --- 5. Figuras --------------------------------------------------------------
d <- res[grupo == "censurados"][, `:=`(
  lim = factor(sprintf("0–%d cm", limite), levels = c("0–30 cm", "0–100 cm")),
  mec = factor(ifelse(mecanismo == "informativo", "Censura informativa", "Censura aleatória"),
               levels = c("Censura aleatória", "Censura informativa")))]
linha_fig <- function(y, rot, acc) {
  ggplot(d, aes(100 * censura_real, .data[[y]], colour = modelo)) +
    geom_line(linewidth = 0.6) + geom_point(size = 1.8) +
    facet_grid(mec ~ lim, scales = "free_y") +
    scale_colour_manual(values = CORES_MODELO) +
    scale_y_continuous(labels = num_br(accuracy = acc)) +
    labs(x = "Proporção de perfis censurados (%)", y = rot, colour = NULL) + theme_tcc() +
    guides(colour = guide_legend(nrow = 2))
}
g1 <- linha_fig("vies_rel_pct", "Viés relativo nos censurados (%)", 1) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3)
salvar_figura(g1, "08_vies_censurados.png", altura_cm = 12, pasta = dir_fig)
salvar_figura(linha_fig("rmse", "RMSE nos censurados (g/m²)", 1), "08_rmse_censurados.png",
              altura_cm = 12, pasta = dir_fig)
salvar_figura(linha_fig("ccc", "CCC nos censurados", 0.01), "08_ccc_censurados.png",
              altura_cm = 12, pasta = dir_fig)
finalizar_log()
