# =============================================================================
# 00_ambiente.R  —  Registro do computador e do software
# Autor: Felipe Brun Vergani (2026)
# TCC: Aprendizado de Máquina na Modelagem de Dados Censurados (estoque de COS)
# -----------------------------------------------------------------------------
# Registra a configuração do equipamento usado no pipeline: processador,
# núcleos físicos e lógicos, memória RAM, sistema operacional, versões do R e
# dos pacotes e fonte de energia. Define também o número de núcleos usado por
# todos os modelos (N_CORES), para que as medidas de eficiência computacional
# sejam comparáveis. Não lê nem altera os dados.
#
# Saídas:
#   outputs/tabelas/00_ambiente.csv   uma linha por item registrado
#   outputs/00_sessionInfo.txt        sessionInfo() completo
#   data/processed/ambiente.rds       N_CORES, lido pelos scripts de modelagem
# =============================================================================

# --- 0. Preparação -----------------------------------------------------------
pacotes <- c("here", "ps", "data.table")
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
here::i_am("scripts/00_ambiente.R")
library(here)

dir.create(here("outputs", "tabelas"), showWarnings = FALSE, recursive = TRUE)
dir.create(here("data", "processed"), showWarnings = FALSE, recursive = TRUE)
kv <- function(k, v) cat(sprintf("  %-34s %s\n", paste0(k, ":"), v))

# --- Configuração -------------------------------------------------------------
# Número de núcleos usado por todos os modelos. Um núcleo fica livre para o
# sistema operacional, para que ele não dispute tempo de CPU durante a medição.
N_CORES <- max(1L, parallel::detectCores(logical = TRUE) - 1L)

# Pacotes cujas versões são registradas
PACOTES_MODELO <- c("ranger", "randomForestSRC", "mgcv", "survival",
                    "VIM", "data.table", "ps", "callr")

# --- 1. Funções auxiliares ---------------------------------------------------
# Executa um comando do sistema e devolve a primeira linha não vazia (ou NA)
cmd1 <- function(cmd, args = character()) {
  out <- tryCatch(suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = FALSE)),
                  error = function(e) character())
  out <- trimws(out); out <- out[nzchar(out)]
  if (length(out)) out[1] else NA_character_
}
ps1 <- function(expr) cmd1("powershell", c("-NoProfile", "-Command", shQuote(expr, "cmd")))

so <- Sys.info()[["sysname"]]

processador <- switch(so,
  Windows = ps1("(Get-CimInstance Win32_Processor).Name"),
  Linux   = sub(".*:\\s*", "", grep("model name", readLines("/proc/cpuinfo"), value = TRUE)[1]),
  Darwin  = cmd1("sysctl", c("-n", "machdep.cpu.brand_string")),
  NA_character_)

ram_gb <- tryCatch(round(ps::ps_system_memory()$total / 1024^3, 1),
                   error = function(e) NA_real_)

energia <- if (so == "Windows") {
  st <- ps1("(Get-CimInstance Win32_Battery).BatteryStatus")
  plano <- ps1("powercfg /getactivescheme")
  bat <- if (is.na(st)) "sem bateria (desktop)" else if (st == "2") "na tomada" else "NA BATERIA"
  paste0(bat, " | ", sub(".*\\((.*)\\).*", "\\1", plano))
} else NA_character_

versao_pacote <- function(p) {
  if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "não instalado"
}

# --- 2. Coleta ---------------------------------------------------------------
amb <- data.frame(
  item = c("Processador", "Núcleos físicos", "Núcleos lógicos (threads)",
           "Núcleos usados pelos modelos (N_CORES)", "Memória RAM (GB)",
           "Sistema operacional", "Versão do R", "Fonte de energia | plano",
           paste("Pacote", PACOTES_MODELO), "Data do registro"),
  valor = c(processador,
            parallel::detectCores(logical = FALSE),
            parallel::detectCores(logical = TRUE),
            N_CORES,
            ram_gb,
            paste(utils::sessionInfo()$running),
            R.version$version.string,
            energia,
            vapply(PACOTES_MODELO, versao_pacote, ""),
            format(Sys.time(), "%Y-%m-%d %H:%M")),
  stringsAsFactors = FALSE)

# --- 3. Relatório ------------------------------------------------------------
cat("\n=== AMBIENTE DE EXECUÇÃO ===\n")
for (i in seq_len(nrow(amb))) kv(amb$item[i], amb$valor[i])

if (so == "Windows" && grepl("BATERIA", energia))
  cat("\n  AVISO: notebook na bateria. Ligue na tomada antes de medir tempos:\n",
      "  na bateria o Windows reduz a frequência do processador.\n")
faltam <- PACOTES_MODELO[vapply(PACOTES_MODELO, versao_pacote, "") == "não instalado"]
if (length(faltam))
  cat("\n  AVISO: pacotes não instalados:", paste(faltam, collapse = ", "), "\n")

cat("\n--- Frase sugerida para a seção 3.8 ---\n")
cat(sprintf(paste0(
  "Os experimentos foram executados em um notebook com processador %s ",
  "(%s núcleos físicos e %s lógicos), %s GB de memória RAM e sistema operacional %s, ",
  "utilizando o R %s. Todos os modelos foram ajustados com %s núcleo(s) de processamento. ",
  "Os principais pacotes utilizados foram ranger %s, randomForestSRC %s, mgcv %s e survival %s.\n"),
  processador, amb$valor[2], amb$valor[3], ram_gb, amb$valor[6],
  paste(R.version$major, R.version$minor, sep = "."), N_CORES,
  versao_pacote("ranger"), versao_pacote("randomForestSRC"),
  versao_pacote("mgcv"), versao_pacote("survival")))

# --- 4. Gravação --------------------------------------------------------------
data.table::fwrite(amb, here("outputs", "tabelas", "00_ambiente.csv"))   # UTF-8
writeLines(capture.output(sessionInfo()), here("outputs", "00_sessionInfo.txt"))
saveRDS(list(N_CORES = N_CORES, tabela = amb), here("data", "processed", "ambiente.rds"))
cat("\n  [salvo] outputs/tabelas/00_ambiente.csv, outputs/00_sessionInfo.txt,",
    "data/processed/ambiente.rds\n\n")
