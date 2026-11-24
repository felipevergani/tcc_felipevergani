# =============================================================================
# R/log.R  —  Cópia do Console em outputs/logs/<script>.log
# Autor: Felipe Brun Vergani (2026)
# =============================================================================
# iniciar_log() abre o arquivo de log e passa a gravar nele tudo o que o script
# imprime no Console (cat/print), sem deixar de mostrar no Console
# (sink com split = TRUE). Se o script parar com erro, a mensagem também é
# gravada. Avisos (warnings) aparecem apenas no Console. finalizar_log() fecha
# o arquivo. Cada execução sobrescreve o log anterior do mesmo script.
# =============================================================================

iniciar_log <- function(nome) {
  while (sink.number() > 0) sink()                             # fecha desvios de saída anteriores
  dir <- here::here("outputs", "logs")
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  arq <- file.path(dir, paste0(nome, ".log"))
  con <- file(arq, open = "wt", encoding = "UTF-8")
  assign(".log_con", con, envir = globalenv())
  sink(con, split = TRUE)
  cat(sprintf("=== %s | inicio: %s ===\n", nome, format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  # Os avisos não são capturados porque, ao executar com Source no RStudio, o R
  # não permite redirecioná-los globalmente.
  # Em caso de erro: grava a mensagem no log e fecha o arquivo
  options(error = function() {
    con <- get0(".log_con", envir = globalenv())
    if (!is.null(con) && isOpen(con)) {
      cat("[ERRO] ", geterrmessage(), "\n", sep = "", file = con)
      cat(sprintf("=== parou com erro: %s ===\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), file = con)
      while (sink.number() > 0) sink()
      close(con)
    }
    options(error = NULL)
  })
  invisible(arq)
}

# Grava a hora de término, encerra o desvio da saída e fecha o arquivo de log
finalizar_log <- function() {
  con <- get0(".log_con", envir = globalenv())
  cat(sprintf("=== fim: %s ===\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  while (sink.number() > 0) sink()
  if (!is.null(con) && isOpen(con)) close(con)
  options(error = NULL)
  invisible(NULL)
}
