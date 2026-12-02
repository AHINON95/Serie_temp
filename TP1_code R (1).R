# =============================================================================
# Séries Temporelles (2A) - ENSAI
# TP 1 : Premiers pas et quelques expériences numériques - code R
# =============================================================================

# =============================================================================
# Exercice 1 : Analyse de la série des températures de Nottingham
# =============================================================================

notten.data <- nottem
summary(notten.data)

# ---- Question 1 : Structure et visualisation -------------------------------

# Structure des données : un objet ts de fréquence 12 (données mensuelles)
str(notten.data)

# Tracé de la série
plot.ts(notten.data, main = "Températures mensuelles à Nottingham (1920-1939)",
        ylab = "Température (°F)", xlab = "Année")

mois <- 1:length(notten.data)
mod_tendance <- lm(notten.data ~ mois)
summary(mod_tendance)

# Installation du package TSA si nécessaire
if (!requireNamespace("TSA", quietly = TRUE)) install.packages("TSA")

# On appelle TSA::periodogram SANS faire library(TSA) :
# le package TSA remplace la fonction acf de R par une version qui supprime
# le retard 0, ce qui fausserait les calculs de l'exercice 3.
p <- TSA::periodogram(notten.data, main = "Périodogramme de la série de températures")
abline(v = 1/12, col = "red", lty = 2, lwd = 2)
text(1/12, 0.9 * max(p$spec), "f = 1/12", pos = 4, col = "red")

# Hauteur du pic à f = 1/12
max(p$spec)

# Même valeur à partir des coefficients de cos1 et sin1 (régression de la question 3)
reg <- lm(notten.data ~ cos(2*pi*mois/12) + sin(2*pi*mois/12))
length(notten.data) / 2 * sum(coef(reg)[2:3]^2)

# Part de la variance due au cycle annuel
max(p$spec) / sum((notten.data - mean(notten.data))^2)

# ---- Question 2 : Création de la base trigonométrique ----------------------

# Code fourni dans l'énoncé
freq <- matrix(1:6, nrow = 1) / 12                 # ligne : 1/12, 2/12, ..., 6/12
time <- matrix(1:length(notten.data), ncol = 1)     # colonne : 1, 2, ..., 240

# time %*% freq est une matrice 240 x 6 dont le terme (t, j) vaut j*t/12.
# On retire la 12e colonne (sin6, nulle).
B <- cbind(cos(2*pi*time %*% freq), sin(2*pi*time %*% freq))[, -12]
B <- as.data.frame(B)
colnames(B) <- c('cos1','cos2','cos3','cos4','cos5','cos6','sin1','sin2','sin3','sin4','sin5')

# Les 6 premières lignes du tableau B
round(head(B), 3)

# ---- Question 3 : Régression harmonique complète ---------------------------

data_base <- data.frame(B, temperature = as.numeric(notten.data))

mod_complet <- lm(temperature ~ ., data = data_base)
summary(mod_complet)

# ---- Question 4 : Régression avec les variables significatives uniquement ---

mod_reduit <- lm(temperature ~ cos1 + sin1 + sin2, data = data_base)
summary(mod_reduit)

# ---- Question 5 : Extraction de la partie saisonnière et des résidus -------

S_t <- mod_reduit$fitted.values
s_t <- ts(S_t, frequency = 12, start = c(1920, 1))

plot.ts(notten.data, main = "Série observée et partie saisonnière estimée",
        ylab = "Température (°F)")
lines(s_t, col = "red", lty = 2, lwd = 2)
legend("topleft", bg = "white", legend = c("Données observées", "Partie saisonnière S_t"),
       col = c("black", "red"), lty = c(1, 2), lwd = c(1, 2))

E_t <- mod_reduit$residuals
e_t <- ts(E_t, frequency = 12, start = c(1920, 1))

plot(e_t, main = "Résidus de la régression harmonique",
     ylab = "Résidus (°F)", col = "darkblue")
abline(h = 0, col = "red", lty = 2)

temps <- as.numeric(time)   # les instants t = 1, ..., 240
coeffs <- coef(mod_reduit)
S_t_manuel <- coeffs[1] +
  coeffs[2] * cos(2 * pi * temps / 12) +
  coeffs[3] * sin(2 * pi * temps / 12) +
  coeffs[4] * sin(4 * pi * temps / 12)
E_t_manuel <- as.numeric(notten.data) - S_t_manuel

# Écarts maximaux (de l'ordre de 1e-13 : erreurs d'arrondi)
max(abs(S_t - S_t_manuel))
max(abs(E_t - E_t_manuel))

par(mfrow = c(2, 2))

hist(e_t, breaks = 20, probability = TRUE, col = "lightblue",
     main = "Distribution des résidus", xlab = "Résidus")
curve(dnorm(x, mean = mean(e_t), sd = sd(e_t)), add = TRUE, col = "red", lwd = 2)

qqnorm(e_t, main = "QQ-plot des résidus")
qqline(e_t, col = "red", lwd = 2)

# On utilise E_t (vecteur simple) et non e_t (objet ts) :
# ainsi les retards sont affichés en mois (1, 2, 3...) et non en années (1/12, 2/12...)
acf(E_t, main = "ACF des résidus")
pacf(E_t, main = "PACF des résidus")

par(mfrow = c(1, 1))

# ---- Question 6 : Représentation simultanée --------------------------------

par(mfrow = c(3, 1))

plot.ts(notten.data, main = "Données observées X_t", ylab = "°F")
plot.ts(s_t, main = "Partie saisonnière estimée S_t", ylab = "°F", col = "red")
plot.ts(e_t, main = "Résidus e_t", ylab = "°F", col = "darkblue")
abline(h = 0, lty = 2, col = "gray")

par(mfrow = c(1, 1))

# ---- Question 7 : Filtre de différenciation saisonnière --------------------

D_12 <- diff(notten.data, lag = 12)   # commence en janvier 1921

plot(D_12, col = "red", lty = 2, lwd = 2,
     ylab = "°F", main = "Résidus de régression vs série différenciée",
     ylim = range(c(D_12, e_t)))
lines(e_t, col = "black")
abline(h = 0, lty = 2, col = "gray")
legend("topleft", bg = "white",
       legend = c("Série différenciée D_12", "Résidus de régression e_t"),
       col = c("red", "black"), lty = c(2, 1), lwd = c(2, 1))

plot(density(e_t), lwd = 2,
     main = "Densités : résidus e_t vs série différenciée D_12",
     xlab = "Valeur", xlim = range(c(e_t, D_12)))
lines(density(D_12), col = "red", lwd = 2, lty = 2)
legend("topright", bg = "white", legend = c("e_t (résidus)", "D_12 (différenciation)"),
       col = c("black", "red"), lwd = 2, lty = c(1, 2))

# Comparaison des variances
var(e_t)
var(D_12)

# ---- Question 8 : Filtre de moyenne mobile modifiée ------------------------

# stats::filter pour éviter toute confusion avec dplyr::filter
M_6_modif <- stats::filter(notten.data, filter = c(1/24, rep(1/12, 11), 1/24))

plot.ts(notten.data, main = "Série observée et moyenne mobile M_6*",
        ylab = "Température (°F)")
lines(M_6_modif, col = "red", lwd = 2)
legend("topleft", bg = "white", legend = c("Données observées", "Moyenne mobile M_6*"),
       col = c("black", "red"), lty = 1, lwd = c(1, 2))

M_6_centree <- M_6_modif - mean(notten.data)

plot(e_t, ylab = "°F", main = "Résidus e_t et série filtrée par M_6* (recentrée)")
lines(M_6_centree, col = "red", lwd = 2)
abline(h = 0, lty = 2, col = "gray")
legend("topleft", bg = "white", legend = c("Résidus de régression e_t", "M_6* recentrée"),
       col = c("black", "red"), lwd = c(1, 2))

# Comparaison des variances
var(e_t)
var(M_6_centree, na.rm = TRUE)

# ---- Question 9 : Utilisation de la fonction decompose ---------------------

decomposition <- decompose(notten.data, type = "additive")
plot(decomposition)

# Écart maximal entre la tendance de decompose et notre moyenne mobile
max(abs(decomposition$trend - M_6_modif), na.rm = TRUE)

# =============================================================================
# Exercice 2 : Processus MA et fonction d'autocorrélation
# =============================================================================

# ---- Question 1 : Simulation -----------------------------------------------

set.seed(666)
n <- 1000
m <- n + 2

# Deux bruits blancs gaussiens indépendants
epsilon <- rnorm(m, mean = 0, sd = 1)
eta     <- rnorm(m, mean = 0, sd = sqrt(2))

# X_t = 3 + eps_t + 2 eps_{t-1}
X <- 3 + epsilon[-1] + 2 * epsilon[-m]
X <- X[1:n]

# Y_t = eta_t - 1/2 eta_{t-1} + 1/3 eta_{t-2}
Y <- eta[-c(1, 2)] - 1/2 * eta[-c(1, m)] + 1/3 * eta[-c(m - 1, m)]
Y <- Y[1:n]

Z <- X + Y

par(mfrow = c(3, 1))
plot.ts(X, main = "Processus X (MA(1))", ylab = "X_t", col = "blue")
abline(h = 3, col = "red", lty = 2)
plot.ts(Y, main = "Processus Y (MA(2))", ylab = "Y_t", col = "darkgreen")
abline(h = 0, col = "red", lty = 2)
plot.ts(Z, main = "Processus Z = X + Y", ylab = "Z_t", col = "purple")
abline(h = 3, col = "red", lty = 2)
par(mfrow = c(1, 1))

# ---- Question 2 : ACF et PACF empiriques -----------------------------------

par(mfrow = c(1, 2))
acf(X, main = "ACF de X (MA(1))")
pacf(X, main = "PACF de X (MA(1))")
par(mfrow = c(1, 1))

par(mfrow = c(1, 2))
acf(Y, main = "ACF de Y (MA(2))")
pacf(Y, main = "PACF de Y (MA(2))")
par(mfrow = c(1, 1))

par(mfrow = c(1, 2))
acf(Z, main = "ACF de Z = X + Y")
pacf(Z, main = "PACF de Z = X + Y")
par(mfrow = c(1, 1))

# =============================================================================
# Exercice 3 : Processus AR(1) et estimation
# =============================================================================

# ---- Question 1 : Simulation -----------------------------------------------

# Simulation d'un AR(1) ; on renvoie les 'size' dernières valeurs
AR1 <- function(mu, phi, epsilon, size) {
  N <- length(epsilon)
  X <- numeric(N)
  X[1] <- mu + epsilon[1]
  for (t in 2:N) {
    X[t] <- mu + phi * X[t - 1] + epsilon[t]
  }
  return(X[(N - size + 1):N])
}

set.seed(1001)
epsilon1 <- rnorm(1200, sd = sqrt(0.5))   # le même bruit pour les trois valeurs de phi

X1 <- AR1(mu = 1, phi = 0.45, epsilon = epsilon1, size = 1000)
X2 <- AR1(mu = 1, phi = 0.95, epsilon = epsilon1, size = 1000)
X3 <- AR1(mu = 1, phi = 1.00, epsilon = epsilon1, size = 1000)

# ---- Question 2 : Visualisation et commentaires ----------------------------

par(mfrow = c(3, 1))

plot.ts(X1, main = expression(paste("AR(1) avec ", phi, " = 0.45")),
        ylab = expression(X[t]), col = "blue")
abline(h = 1 / (1 - 0.45), col = "red", lty = 2)

plot.ts(X2, main = expression(paste("AR(1) avec ", phi, " = 0.95")),
        ylab = expression(X[t]), col = "darkgreen")
abline(h = 1 / (1 - 0.95), col = "red", lty = 2)

plot.ts(X3, main = expression(paste("AR(1) avec ", phi, " = 1 (marche aléatoire avec dérive)")),
        ylab = expression(X[t]), col = "black")

par(mfrow = c(1, 1))

# ---- Question 3 : Autocorrélation et stationnarité -------------------------

par(mfrow = c(1, 3))
acf(X1, main = expression(paste(phi, " = 0.45")))
acf(X2, main = expression(paste(phi, " = 0.95")))
acf(X3, main = expression(paste(phi, " = 1")))
par(mfrow = c(1, 1))

# ---- Question 4 : Estimation des paramètres par Yule-Walker ----------------

behavior.estimators.AR1 <- function(X) {
  n <- length(X)
  hat.phi    <- rep(NA, n)
  hat.mu     <- rep(NA, n)
  hat.sigma2 <- rep(NA, n)
  
  for (k in 10:n) {
    x <- X[1:k]
    # acf(...)$acf[1] correspond au retard 0 (toujours égal à 1),
    # acf(...)$acf[2] au retard 1
    hat.phi[k]    <- acf(x, lag.max = 1, plot = FALSE)$acf[2]
    hat.mu[k]     <- (1 - hat.phi[k]) * mean(x)
    hat.sigma2[k] <- (1 - hat.phi[k]^2) * var(x)
  }
  return(data.frame(phi = hat.phi, mu = hat.mu, sigma2 = hat.sigma2))
}

E1 <- behavior.estimators.AR1(X1)

par(mfrow = c(3, 1))
plot(E1$phi, type = "l", xlab = "k", ylab = expression(hat(phi)), col = "blue",
     main = expression(paste("Estimation de ", phi, " (vraie valeur = 0.45)")))
abline(h = 0.45, col = "red", lwd = 2, lty = 2)

plot(E1$mu, type = "l", xlab = "k", ylab = expression(hat(mu)), col = "darkgreen",
     main = expression(paste("Estimation de ", mu, " (vraie valeur = 1)")))
abline(h = 1, col = "red", lwd = 2, lty = 2)

plot(E1$sigma2, type = "l", xlab = "k", ylab = expression(hat(sigma)^2), col = "purple",
     main = expression(paste("Estimation de ", sigma^2, " (vraie valeur = 0.5)")))
abline(h = 0.5, col = "red", lwd = 2, lty = 2)
par(mfrow = c(1, 1))

E2 <- behavior.estimators.AR1(X2)

par(mfrow = c(3, 1))
plot(E2$phi, type = "l", xlab = "k", ylab = expression(hat(phi)), col = "blue",
     main = expression(paste("Estimation de ", phi, " (vraie valeur = 0.95)")))
abline(h = 0.95, col = "red", lwd = 2, lty = 2)

plot(E2$mu, type = "l", xlab = "k", ylab = expression(hat(mu)), col = "darkgreen",
     main = expression(paste("Estimation de ", mu, " (vraie valeur = 1)")))
abline(h = 1, col = "red", lwd = 2, lty = 2)

plot(E2$sigma2, type = "l", xlab = "k", ylab = expression(hat(sigma)^2), col = "purple",
     main = expression(paste("Estimation de ", sigma^2, " (vraie valeur = 0.5)")))
abline(h = 0.5, col = "red", lwd = 2, lty = 2)
par(mfrow = c(1, 1))

# Moyenne et variance empiriques de X3 sur les k premières valeurs
sapply(c(100, 500, 1000), function(k) round(mean(X3[1:k])))
sapply(c(100, 500, 1000), function(k) round(var(X3[1:k])))

mean(diff(X3))   # estimation de mu (vraie valeur 1)
var(diff(X3))    # estimation de sigma^2 (vraie valeur 0.5)

# ---- Question 5 : Prévision à un pas ---------------------------------------

Prevision.AR1_1 <- function(X) {
  n <- length(X)
  previ <- rep(NA, n)          # previ[k+1] = prévision de X[k+1] faite à la date k
  
  for (k in 10:(n - 1)) {
    x <- X[1:k]
    hat.phi <- acf(x, lag.max = 1, plot = FALSE)$acf[2]
    hat.mu  <- (1 - hat.phi) * mean(x)
    previ[k + 1] <- hat.mu + hat.phi * X[k]
  }
  return(previ)
}

Prev.X1 <- Prevision.AR1_1(X1)

plot.ts(X1, main = expression(paste("Prévision à un pas, ", phi, " = 0.45")),
        ylab = expression(X[t]))
lines(Prev.X1, col = "red", lty = 2)
legend("topright", bg = "white", legend = c("Vraie série", "Prévisions"),
       col = c("black", "red"), lty = c(1, 2))

Prev.X2 <- Prevision.AR1_1(X2)

plot.ts(X2, main = expression(paste("Prévision à un pas, ", phi, " = 0.95")),
        ylab = expression(X[t]))
lines(Prev.X2, col = "red", lty = 2)
legend("topright", bg = "white", legend = c("Vraie série", "Prévisions"),
       col = c("black", "red"), lty = c(1, 2))

# Variance de l'erreur de prévision (on ignore le début, où les estimations sont instables)
idx <- 101:1000
c(phi_0.45 = var(X1[idx] - Prev.X1[idx]),
  phi_0.95 = var(X2[idx] - Prev.X2[idx]))

# Variance des séries elles-mêmes
c(phi_0.45 = var(X1), phi_0.95 = var(X2))

# =============================================================================
# Exercice 4 : Processus MA(2) et prévision
# =============================================================================

# ---- Question 1 : Simulation -----------------------------------------------

set.seed(134)

mu     <- 3
theta1 <- 1/2
theta2 <- -1/3
n      <- 300

# Il faut n + 2 valeurs du bruit (deux valeurs avant le début)
bruit <- rnorm(n + 2, mean = 0, sd = 1)
N <- length(bruit)

# Même technique de décalage qu'à l'exercice 2
X <- mu + bruit[-c(1, 2)] + theta1 * bruit[-c(1, N)] + theta2 * bruit[-c(N - 1, N)]

plot.ts(X, main = "Trajectoire simulée d'un processus MA(2)",
        ylab = expression(X[t]), col = "darkblue")
abline(h = mu, col = "red", lty = 2, lwd = 2)
legend("topright", bg = "white", legend = c("Série X_t", "Moyenne théorique m = 3"),
       col = c("darkblue", "red"), lty = c(1, 2))

# ---- Question 2 : Estimation des paramètres par maximum de vraisemblance ---

# order = c(0, 0, 2) : pas de partie AR, pas de différenciation, MA d'ordre 2
ma2 <- arima(X[1:200], order = c(0, 0, 2), include.mean = TRUE)
ma2

# Comparaison avec les vraies valeurs
data.frame(vraie_valeur = c(theta1, theta2, mu),
           estimation   = round(coef(ma2), 3),
           row.names    = c("theta1", "theta2", "m"))

# ---- Question 3 : Prévision et comparaison avec les vraies valeurs ---------

# Vérification de l'inversibilité : modules des racines de 1 + theta1 z + theta2 z^2
Mod(polyroot(c(1, theta1, theta2)))

# Paramètres estimés (question 2)
m_est      <- as.numeric(coef(ma2)["intercept"])
theta1_est <- as.numeric(coef(ma2)["ma1"])
theta2_est <- as.numeric(coef(ma2)["ma2"])

# Les deux derniers résidus estiment eps_200 et eps_199
residus <- as.numeric(residuals(ma2))
round(c(eps_200 = residus[200], eps_199 = residus[199]), 3)

# Prévisions pour h = 1, h = 2 et h >= 3
prev_h1 <- m_est + theta1_est * residus[200] + theta2_est * residus[199]
prev_h2 <- m_est + theta2_est * residus[200]
prev_h3 <- m_est
round(c(h1 = prev_h1, h2 = prev_h2, h3_et_plus = prev_h3), 3)

prevision <- predict(ma2, n.ahead = 100)   # prévisions pour t = 201, ..., 300
temps_prev <- 201:300

# Bornes de l'intervalle de prévision à 95 %
borne_inf <- prevision$pred - 1.96 * prevision$se
borne_sup <- prevision$pred + 1.96 * prevision$se

# On laisse un peu de place en haut du graphique pour la légende
plot(1:200, X[1:200], type = "l", xlim = c(1, 300),
     ylim = c(min(X, borne_inf), max(X, borne_sup) + 1.5),
     main = "Prévisions du MA(2) et vraies valeurs",
     xlab = "Temps", ylab = expression(X[t]))
lines(temps_prev, X[201:300], col = "red")
lines(temps_prev, prevision$pred, col = "blue", lwd = 2, lty = 2)
lines(temps_prev, borne_inf, col = "darkgreen", lty = 3)
lines(temps_prev, borne_sup, col = "darkgreen", lty = 3)
legend("topleft", bg = "white", cex = 0.8,
       legend = c("Observations (1-200)", "Vraies valeurs (201-300)",
                  "Prévisions", "Intervalle de prévision à 95 %"),
       col = c("black", "red", "blue", "darkgreen"), lty = c(1, 1, 2, 3))

# Vérification : écarts-types de prévision donnés par predict (h = 1 à 5)
round(prevision$se[1:5], 3)

# Valeurs attendues avec les paramètres estimés
s2 <- ma2$sigma2
t1 <- as.numeric(coef(ma2)["ma1"])
t2 <- as.numeric(coef(ma2)["ma2"])
round(c(h1 = sqrt(s2),
        h2 = sqrt(s2 * (1 + t1^2)),
        h3 = sqrt(s2 * (1 + t1^2 + t2^2))), 3)

prev_manuel <- c(prev_h1, prev_h2, rep(prev_h3, 98))   # h = 1, 2, puis 3 à 100

# Comparaison avec predict sur les 4 premiers horizons
round(rbind(manuel = prev_manuel[1:4], predict = prevision$pred[1:4]), 4)
