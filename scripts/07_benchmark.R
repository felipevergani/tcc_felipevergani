# =============================================================================
# 07_benchmark.R  —  Comparação dos modelos (benchmark)
# Autor: Felipe Brun Vergani (2026)
# TCC: Aprendizado de Máquina na Modelagem de Dados Censurados (estoque de COS)
# -----------------------------------------------------------------------------
# Reúne as predições fora da dobra dos scripts 03 a 06 (mesmas dobras
# espaciais) e calcula, com os mesmos critérios para todos os modelos:
#   A. métricas gerais nos perfis completos: RMSE, MAE, CCC, viés, R² e a razão
#      dp(predito)/dp(observado), que mede o achatamento das predições;
#   B. limite inferior: percentual de perfis censurados com predição abaixo do
#      valor observado (erro certo, pois o estoque real é no mínimo o observado);
#   C. variabilidade entre dobras: métricas por dobra (média e desvio-padrão);
#   D. métricas por grupo de bioma;
#   E. eficiência computacional: tempo, CPU e memória dos scripts 03 a 06;
#   F. comparação pareada por dobra entre os modelos.
# Modelos: RF (todos os perfis), RF casos completos, IPC-RF, RSF e GAM; conjuntos
# ampliado e base; limites de 30 e 100 cm; escala bruta. A incerteza das
# predições do modelo final é tratada no 08b.
# Entradas: outputs/tabelas/03_baseline_rf_pred.csv, 04_rsf_pred.csv,
#           05_ipc_rf_pred.csv, 06_gam_pred.csv, 0[3-6]_eficiencia.csv
#           data/processed/perfil_sobrevivencia.rds (bioma de cada perfil)
# Saídas:   outputs/tabelas/07_benchmark.csv, 07_benchmark_dobras.csv,
#           07_biomas.csv, 07_eficiencia.csv, 07_pareado_dobras.csv, 07_vitorias_dobras.csv
#           outputs/figuras/07_*.png; outputs/logs/07_benchmark.log
# =============================================================================

# --- 0. Preparação -----------------------------------------------------------
pacotes <- c("here", "data.table", "ggplot2", "patchwork")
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
here::i_am("scripts/07_benchmark.R")
library(here); library(data.table); library(ggplot2); library(patchwork)
source(here("R", "metricas.R"))
source(here("R", "tema_figuras.R"))
source(here("R", "log.R"))
iniciar_log("07_benchmark")   # copia a saída do Console em outputs/logs/

dir_tab <- here("outputs", "tabelas"); dir_fig <- here("outputs", "figuras")
.linha <- function(ch = "=", n = 78) cat(strrep(ch, n), "\n", sep = "")
secao  <- function(txt) { cat("\n"); .linha("="); cat("  ", toupper(txt), "\n", sep = ""); .linha("=") }
kv     <- function(k, v) cat(sprintf("  %-46s %s\n", paste0(k, ":"), v))
options(width = 200)

MODELOS <- c("RF", "RF casos completos", "IPC-RF", "RSF", "GAM")   # ordem dos modelos nas tabelas e figuras
rot_lim <- function(L) factor(sprintf("0–%s cm", L), levels = c("0–30 cm", "0–100 cm"))

# Grupo de bioma, igual ao do 01
grupo_bioma <- function(b) {
  b <- as.character(b)
  fifelse(grepl("Amaz", b, useBytes = TRUE), "Amazônia",
  fifelse(grepl("Cerrado|Pantanal", b, useBytes = TRUE), "Cerrado + Pantanal",
  fifelse(grepl("Mata Atl|Pampa", b, useBytes = TRUE), "Mata Atlântica + Pampa",
  fifelse(grepl("Caatinga", b, useBytes = TRUE), "Caatinga", NA_character_))))
}

# --- 1. Predições fora da dobra ----------------------------------------------
secao("1. Reunir as predicoes de 03 a 06")
arqs <- c("03_baseline_rf_pred.csv", "04_rsf_pred.csv", "05_ipc_rf_pred.csv", "06_gam_pred.csv")
faltam <- arqs[!file.exists(file.path(dir_tab, arqs))]
if (length(faltam)) stop("Rode antes os scripts que geram: ", paste(faltam, collapse = ", "))
cols <- c("modelo", "conjunto", "limite", "escala", "id", "fold", "evento", "obs", "pred")
pr <- rbindlist(lapply(arqs, function(a) fread(file.path(dir_tab, a), select = cols, encoding = "UTF-8")))
pr <- pr[escala == "bruta"]
pr[, modelo := factor(modelo, levels = MODELOS)]

perfil <- readRDS(here("data", "processed", "perfil_sobrevivencia.rds"))
perfil[, id := enc2utf8(as.character(id))]; pr[, id := enc2utf8(as.character(id))]
pr <- merge(pr, perfil[, .(id, grupo = grupo_bioma(bioma))], by = "id", all.x = TRUE)
print(pr[, .(perfis = .N, completos = sum(evento == 1)), by = .(modelo, conjunto, limite)][order(conjunto, limite, modelo)])
kv("Perfis sem grupo de bioma", pr[is.na(grupo), uniqueN(id)])
# Confere se todos os modelos têm os mesmos perfis em cada limite
chk <- pr[, .(n = .N), by = .(modelo, conjunto, limite)][, uniqueN(n), by = limite]
if (any(chk$V1 > 1)) cat("  AVISO: numero de perfis difere entre modelos em algum limite\n")

# --- 2. Métricas -------------------------------------------------------------
metricas <- function(d) {
  uc <- d$evento == 1 & is.finite(d$pred); ce <- d$evento == 0 & is.finite(d$pred)
  m <- metricas_resumo(d$obs[uc], d$pred[uc])
  data.table(m, dp_pred_dp_obs = sd(d$pred[uc]) / sd(d$obs[uc]),
             n_censurados = sum(ce),
             viol_lim_inf_pct = if (any(ce)) 100 * mean(d$pred[ce] < d$obs[ce]) else NA_real_)
}

secao("A/B. Metricas gerais (perfis completos) e limite inferior (censurados)")
bench <- pr[, metricas(.SD), by = .(conjunto, limite, modelo)][order(conjunto, limite, modelo)]
print(bench[, .(conjunto, limite, modelo, n, rmse = round(rmse), mae = round(mae), ccc = round(ccc, 3),
                vies = round(vies), r2 = round(r2, 3), dp_ratio = round(dp_pred_dp_obs, 2),
                viol_lim_inf_pct = round(viol_lim_inf_pct, 1))])
fwrite(bench, file.path(dir_tab, "07_benchmark.csv"))

secao("C. Variabilidade entre dobras (media e dp das 10 dobras)")
dob <- pr[, metricas(.SD), by = .(conjunto, limite, modelo, fold)]
fwrite(dob, file.path(dir_tab, "07_benchmark_dobras.csv"))
dob_res <- dob[, .(rmse_media = round(mean(rmse)), rmse_dp = round(sd(rmse)),
                   ccc_media = round(mean(ccc, na.rm = TRUE), 3), ccc_dp = round(sd(ccc, na.rm = TRUE), 3),
                   vies_media = round(mean(vies)), vies_dp = round(sd(vies))),
               by = .(conjunto, limite, modelo)][order(conjunto, limite, modelo)]
print(dob_res)
cat("  Criterio da secao 3.5: diferencas de RMSE menores que o dp entre dobras = desempenho equivalente.\n")

secao("D. Analise por bioma (conjunto ampliado)")
bio <- pr[!is.na(grupo), metricas(.SD), by = .(conjunto, limite, grupo, modelo)][order(conjunto, limite, grupo, modelo)]
fwrite(bio, file.path(dir_tab, "07_biomas.csv"))
print(bio[conjunto == "ampliado", .(limite, grupo, modelo, n, rmse = round(rmse), ccc = round(ccc, 3),
                                    vies = round(vies), viol_lim_inf_pct = round(viol_lim_inf_pct, 1))])
cens_bio <- pr[conjunto == "ampliado" & modelo == "RF", .(censura_pct = round(100 * mean(evento == 0), 1)),
               by = .(limite, grupo)][order(limite, grupo)]
cat("\n  Censura por grupo de bioma (para cruzar com o ganho dos modelos):\n"); print(cens_bio)

secao("E. Eficiencia computacional (media por dobra)")
ef <- rbindlist(lapply(sprintf("0%d_eficiencia.csv", 3:6), function(a) {
  f <- file.path(dir_tab, a)
  if (!file.exists(f)) return(NULL)
  fread(f, colClasses = list(character = "limite"), encoding = "UTF-8")
}), fill = TRUE)[escala == "bruta"]
ef[, modelo := factor(modelo, levels = MODELOS)]
print(ef[order(conjunto, limite, modelo), .(conjunto, limite, modelo, tempo_ajuste_s, tempo_predicao_s,
                                            cpu_ajuste_s, razao_cpu, mem_pico_mb)])
fwrite(ef, file.path(dir_tab, "07_eficiencia.csv"))
cat("  GAM: um ajuste serve aos dois limites (limite = 30+100).\n")

secao("F. Comparacao pareada por dobra (modelo A x modelo B, mesmas dobras)")
# Cada dobra é um conjunto diferente de levantamentos: o erro varia muito entre
# dobras, mas os modelos são avaliados nas mesmas dobras, e a comparação dobra a
# dobra elimina essa variação. Para cada par: diferença média (A - B), desvio-padrão
# da diferença, em quantas das 10 dobras A vence e o p-valor do teste de Wilcoxon
# pareado (com 10 dobras, apenas diferenças muito consistentes ficam abaixo de 0,05).
pares <- combn(MODELOS, 2, simplify = FALSE)
pareado <- rbindlist(lapply(pares, function(pp) {
  a <- dob[modelo == pp[1], .(conjunto, limite, fold, rmse_a = rmse, ccc_a = ccc, vies_a = vies,
                               viol_a = viol_lim_inf_pct)]
  b <- dob[modelo == pp[2], .(conjunto, limite, fold, rmse_b = rmse, ccc_b = ccc, vies_b = vies,
                               viol_b = viol_lim_inf_pct)]
  m <- merge(a, b, by = c("conjunto", "limite", "fold"))
  m[, .(modelo_a = pp[1], modelo_b = pp[2], dobras = .N,
        dif_rmse_media = round(mean(rmse_a - rmse_b)), dif_rmse_dp = round(sd(rmse_a - rmse_b)),
        a_menor_rmse = sum(rmse_a < rmse_b),
        p_rmse = signif(suppressWarnings(wilcox.test(rmse_a, rmse_b, paired = TRUE)$p.value), 2),
        dif_ccc_media = round(mean(ccc_a - ccc_b), 3), dif_ccc_dp = round(sd(ccc_a - ccc_b), 3),
        a_maior_ccc = sum(ccc_a > ccc_b),
        p_ccc = signif(suppressWarnings(wilcox.test(ccc_a, ccc_b, paired = TRUE)$p.value), 2),
        a_menor_vies_abs = sum(abs(vies_a) < abs(vies_b)),
        a_menor_viol = sum(viol_a < viol_b, na.rm = TRUE)),
    by = .(conjunto, limite)]
}))
setorder(pareado, conjunto, limite, modelo_a, modelo_b)
fwrite(pareado, file.path(dir_tab, "07_pareado_dobras.csv"))
print(pareado[conjunto == "ampliado"])
cat("  Leitura: dif = A - B. a_menor_rmse / a_maior_ccc = dobras (de 10) em que A foi melhor.\n",
    " Vantagem consistente: A vence em >= 8 de 10 dobras (p de Wilcoxon <= 0,05 exige 9-10).\n")

# Resumo: vitórias de cada modelo contra todos os outros (CCC e RMSE), por limite
vit <- rbind(pareado[, .(conjunto, limite, modelo = modelo_a, venc_ccc = a_maior_ccc, venc_rmse = a_menor_rmse)],
             pareado[, .(conjunto, limite, modelo = modelo_b, venc_ccc = dobras - a_maior_ccc,
                         venc_rmse = dobras - a_menor_rmse)])
vit <- vit[, .(vitorias_ccc = sum(venc_ccc), vitorias_rmse = sum(venc_rmse)), by = .(conjunto, limite, modelo)]
vit[, modelo := factor(modelo, levels = MODELOS)]
cat("\n  Vitorias por dobra contra os outros 4 modelos (maximo 40):\n")
print(vit[order(conjunto, limite, -vitorias_ccc)])
fwrite(vit, file.path(dir_tab, "07_vitorias_dobras.csv"))

# --- 3. Figuras (conjunto ampliado) ------------------------------------------
secao("Figuras")
amp <- copy(bench[conjunto == "ampliado"])[, lim := rot_lim(limite)]
barra <- function(d, y, rotulo_y, acc) {
  ggplot(d, aes(modelo, get(y), fill = modelo)) +
    geom_col(width = 0.65) + facet_wrap(~ lim, scales = "free_y") +
    geom_text(aes(label = num_br(accuracy = acc)(get(y)),
                  vjust = ifelse(get(y) >= 0, -0.3, 1.2)), size = 2.6, family = FONTE_FIG) +
    scale_fill_manual(values = CORES_MODELO, guide = "none") +
    scale_y_continuous(labels = num_br(), expand = expansion(mult = c(0.08, 0.12))) +
    labs(x = NULL, y = rotulo_y) + theme_tcc() +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))
}
g1 <- (barra(amp, "rmse", "RMSE (g/m²)", 1) / barra(amp, "ccc", "CCC", 0.001) /
       (barra(amp, "vies", "Viés (g/m²)", 1) + geom_hline(yintercept = 0, linewidth = 0.3))) +
      plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
salvar_figura(g1, "07_metricas_modelos.png", altura_cm = 22, pasta = dir_fig)

g2 <- barra(amp, "viol_lim_inf_pct", "Censurados com predição\nabaixo do observado (%)", 0.1)
salvar_figura(g2, "07_limite_inferior.png", altura_cm = 8, pasta = dir_fig)

b100 <- bio[conjunto == "ampliado"][, `:=`(lim = rot_lim(limite), grupo = factor(grupo, levels = names(CORES_BIOMA)))]
g3 <- ggplot(b100, aes(modelo, grupo, fill = ccc)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = num_br(accuracy = 0.01)(ccc)), size = 2.8, family = FONTE_FIG) +
  facet_wrap(~ lim) +
  scale_fill_gradient(low = "white", high = CORES_MODELO[["RSF"]], labels = num_br(accuracy = 0.1)) +
  labs(x = NULL, y = NULL, fill = "CCC") + theme_tcc() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), panel.grid = element_blank(),
        axis.line = element_blank())
salvar_figura(g3, "07_biomas_ccc.png", altura_cm = 9, pasta = dir_fig)

ef_f <- ef[conjunto == "ampliado"][, lim := ifelse(limite == "30+100", "GAM (30+100)", paste0("0–", limite, " cm"))]
g4 <- ggplot(ef_f, aes(tempo_ajuste_s, mem_pico_mb, colour = modelo, shape = lim)) +
  geom_point(size = 3) +
  scale_x_log10(labels = num_br(accuracy = 1)) + scale_y_log10(labels = num_br(accuracy = 1)) +
  scale_colour_manual(values = CORES_MODELO) +
  labs(x = "Tempo de ajuste por dobra (s, escala log)", y = "Pico de memória (MB, escala log)",
       colour = NULL, shape = NULL) + theme_tcc() +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
salvar_figura(g4, "07_eficiencia.png", altura_cm = 10, pasta = dir_fig)

d5 <- dob[conjunto == "ampliado"][, lim := rot_lim(limite)]
g5 <- ggplot(d5, aes(modelo, ccc)) +
  geom_line(aes(group = fold), colour = "grey75", linewidth = 0.3) +
  geom_point(aes(colour = modelo), size = 1.4, alpha = 0.8) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 3, fill = "white", colour = "black") +
  facet_wrap(~ lim) +
  scale_colour_manual(values = CORES_MODELO, guide = "none") +
  scale_y_continuous(labels = num_br(accuracy = 0.1)) +
  labs(x = NULL, y = "CCC em cada dobra (losango = média)") + theme_tcc() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
salvar_figura(g5, "07_dobras_ccc.png", altura_cm = 9, pasta = dir_fig)

finalizar_log()
