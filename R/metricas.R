# =============================================================================
# R/metricas.R  —  Métricas de avaliação usadas por todos os modelos
# Autor: Felipe Brun Vergani (2026)
# =============================================================================
# Define em um único lugar as métricas de desempenho (RMSE, MAE, CCC, viés e
# R²), para que tenham a mesma definição em todos os scripts de modelagem.
# Em todas as funções, 'obs' são os valores observados e 'pred' as predições.
# -----------------------------------------------------------------------------

# Raiz do erro quadrático médio
rmse <- function(obs, pred) {
  sqrt(mean((pred - obs)^2, na.rm = TRUE))
}

# Erro absoluto médio
mae <- function(obs, pred) {
  mean(abs(pred - obs), na.rm = TRUE)
}

# Coeficiente de correlação de concordância (Lin, 1989): combina a correlação
# entre observado e predito com o afastamento da linha 1:1
ccc <- function(obs, pred) {
  ok <- is.finite(obs) & is.finite(pred)
  obs <- obs[ok]; pred <- pred[ok]
  mo <- mean(obs); mp <- mean(pred)
  vo <- mean((obs - mo)^2); vp <- mean((pred - mp)^2)
  cov_op <- mean((obs - mo) * (pred - mp))
  (2 * cov_op) / (vo + vp + (mo - mp)^2)
}

# Viés médio (positivo = superestima; negativo = subestima)
vies <- function(obs, pred) {
  mean(pred - obs, na.rm = TRUE)
}

# Coeficiente de determinação (R²) em relação à média dos observados
r2 <- function(obs, pred) {
  1 - sum((obs - pred)^2, na.rm = TRUE) / sum((obs - mean(obs, na.rm = TRUE))^2, na.rm = TRUE)
}

# Resumo das métricas em um data.frame de uma linha
metricas_resumo <- function(obs, pred) {
  data.frame(n = sum(is.finite(obs) & is.finite(pred)),
             rmse = rmse(obs, pred), mae = mae(obs, pred),
             ccc = ccc(obs, pred), vies = vies(obs, pred), r2 = r2(obs, pred))
}
