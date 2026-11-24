# =============================================================================
# R/eficiencia.R  —  Medição da eficiência computacional
# Autor: Felipe Brun Vergani (2026)
# =============================================================================
# Usado pelos scripts de modelos (03 a 06) para medir, em cada dobra:
#   - o tempo decorrido (s) do ajuste e da predição;
#   - o tempo de CPU (s) do ajuste (user + system, somado entre os núcleos) e a
#     razão CPU/decorrido, que indica quantos núcleos o algoritmo usou de fato;
#   - o pico de memória RAM do processo (MB) e o incremento em relação ao início.
#
# Cada ajuste roda em um processo separado do R (pacote callr). As funções gc()
# e peakRAM enxergam apenas a memória gerenciada pelo R, enquanto ranger e
# randomForestSRC alocam memória em C/C++, visível apenas no pico do processo
# do sistema operacional. Em um processo novo, o pico medido pertence somente
# àquele ajuste.
# =============================================================================

# Pico de memória do processo atual, em MB (Windows: peak working set; Linux: VmHWM)
pico_mem_mb <- function() {
  if (.Platform$OS.type == "windows") {
    mi <- ps::ps_memory_info(ps::ps_handle())
    return(unname(mi[["peak_wset"]]) / 1024^2)
  }
  st <- tryCatch(readLines("/proc/self/status"), error = function(e) character())
  l  <- grep("^VmHWM", st, value = TRUE)
  if (length(l)) as.numeric(gsub("[^0-9]", "", l)) / 1024 else NA_real_
}

# Executa o ajuste e a predição medindo tempo, CPU e memória.
#   ajustar(tr, extra) devolve o modelo; prever(modelo, te, extra) devolve as predições.
#   As duas funções chamam os pacotes com '::' porque rodam em um processo novo,
#   que não herda os pacotes carregados na sessão.
#   isolar = TRUE: ajuste em processo separado (memória medida corretamente; mais lento)
#   isolar = FALSE: ajuste no mesmo processo (mais rápido; memória não medida)
rodar_medido <- function(ajustar, prever, tr, te, extra = list(), isolar = TRUE) {
  nucleo <- function(ajustar, prever, tr, te, extra, pico) {
    m0 <- pico()
    t1 <- system.time(mod  <- ajustar(tr, extra))
    t2 <- system.time(pred <- prever(mod, te, extra))
    list(pred = pred, t1 = t1, t2 = t2, m0 = m0, m1 = pico())
  }
  r <- if (isolar) {
    callr::r(nucleo, args = list(ajustar = ajustar, prever = prever, tr = tr, te = te,
                                 extra = extra, pico = pico_mem_mb))
  } else {
    out <- nucleo(ajustar, prever, tr, te, extra, function() NA_real_)
    out
  }
  cpu <- function(t) sum(t[c("user.self", "sys.self")], na.rm = TRUE)
  list(pred = r$pred,
       eficiencia = data.frame(
         tempo_ajuste_s    = unname(r$t1["elapsed"]),
         tempo_predicao_s  = unname(r$t2["elapsed"]),
         cpu_ajuste_s      = cpu(r$t1),
         razao_cpu         = cpu(r$t1) / max(unname(r$t1["elapsed"]), 1e-9),
         mem_pico_mb       = r$m1,
         mem_incremento_mb = r$m1 - r$m0))
}

# Resumo da eficiência: média e desvio-padrão entre as dobras, por grupo 'por'
resumir_eficiencia <- function(ef, por) {
  data.table::setDT(ef)
  med <- c("tempo_ajuste_s", "tempo_predicao_s", "cpu_ajuste_s", "razao_cpu",
           "mem_pico_mb", "mem_incremento_mb")
  ef[, c(lapply(.SD, function(x) round(mean(x, na.rm = TRUE), 2)),
         setNames(lapply(.SD, function(x) round(sd(x, na.rm = TRUE), 2)), paste0(med, "_dp"))),
     by = por, .SDcols = med]
}
