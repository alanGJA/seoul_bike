# ============================================================
# Proyecto final de Estadística Avanzada
# ¿Cuántas bicicletas pedirá Seúl en la próxima hora?
# García Juanillo Alan · Reyes León Ángel Eduardo · ESCOM-IPN 6AM1
#
# Mismo código que Proyecto_GJA_RLAE.ipynb, en un solo script.
# Ejecutar desde la carpeta del repositorio: Rscript proyecto.R
# Las gráficas se guardan en Rplots.pdf.
# ============================================================

library(glmnet)
library(leaps)     ### install.packages("leaps")
library(boot)      ### contiene a cv.glm
library(splines)
library(corrplot)  ### install.packages("corrplot")
library(nnGarrote) ### install.packages("nnGarrote")

bike <- read.csv("seoul_bike.csv")
dim(bike)
head(bike)

table(bike$Functioning) ### horas con y sin servicio
tapply(bike$Bikes, bike$Functioning, sum) ### total de rentas en cada caso

bike <- bike[bike$Functioning == "Yes", ] ### solo horas con servicio

dia <- as.numeric(as.Date(bike$Date, format = "%d/%m/%Y") - as.Date("2017-12-01")) + 1 ### dia del 1 al 365
tiempo <- (dia - 1)*24 + bike$Hour ### numero de hora desde el inicio

bike <- bike[, -c(1, 14)] ### se quitan Date y Functioning

bike$Seasons <- factor(bike$Seasons, levels = c("Winter", "Spring", "Summer", "Autumn"))
bike$Holiday <- factor(bike$Holiday, levels = c("No Holiday", "Holiday"))

set.seed(1)
folds.dia <- sample(rep(1:10, length = 365))[dia] ### grupo de validacion cruzada: las horas de un dia van juntas


dim(bike)
sum(is.na(bike)) ### debe ser 0
summary(bike)


# === 1. Correlación ===
options(repr.plot.width=12, repr.plot.height=12)
par(mfrow = c(1, 1), bg = "white") ### fondo blanco

mat = cor(bike[, 1:10]) ### solo variables numericas
corrplot(mat, method="number")


# === 2. Componentes principales ===

# --- 2.1 Temperatura y punto de rocío ---
X2 <- bike[, c("Temperature", "Dew")]

S <- cov(X2) ### matriz de covarianza
S

eig <- eigen(S) ### valores y vectores propios de S
eig

eig$values / sum(eig$values) ### proporcion de varianza de cada componente
colMeans(X2) ### medias para centrar

m <- colMeans(X2)
a1 <- eig$vectors[, 1] ### direccion de y1
a2 <- eig$vectors[, 2] ### direccion de y2

options(repr.plot.width=8, repr.plot.height=8)
par(mfrow = c(1, 1), bg = "white")
plot(X2$Temperature, X2$Dew, col = "gray", asp = 1,
     xlab = "Temperatura (°C)", ylab = "Punto de rocío (°C)",
     main = "Componentes principales de Temperature y Dew")
abline(m[2] - a1[2]/a1[1]*m[1], a1[2]/a1[1], lwd = 3, col = "red")  ### recta de y1 por la media
abline(m[2] - a2[2]/a2[1]*m[1], a2[2]/a2[1], lwd = 3, col = "blue") ### recta de y2 por la media

legend("topleft", lty=1, lwd=3, c("y1", "y2"), col=c("red", "blue"))

A.star <- t(eig$vectors %*% diag(sqrt(eig$values))) ### renglon k: sqrt(lambda_k) * a_k
A.star

t(A.star) %*% A.star ### se recupera la matriz de covarianza
S


# --- 2.2 Las 8 variables del clima ---
W <- bike[, c("Temperature", "Humidity", "Wind", "Visibility", "Dew", "Solar", "Rainfall", "Snowfall")]

R <- cov(scale(W)) ### covarianza de las variables estandarizadas = matriz de correlacion
eig.w <- eigen(R)

round(eig.w$values, 3)                                ### varianza de cada componente
round(eig.w$values / sum(eig.w$values), 3)            ### proporcion
round(cumsum(eig.w$values) / sum(eig.w$values), 3)    ### proporcion acumulada

A <- eig.w$vectors
rownames(A) <- names(W)
colnames(A) <- paste0("y", 1:8)
round(A, 3) ### coeficientes de cada componente

options(repr.plot.width=20, repr.plot.height=6)
par(mfrow = c(1, 3), bg = "white")

plot(eig.w$values, type = "b", xlab = "Componente", ylab = "Valor propio",
     main = "Varianza de cada componente")
abline(h = 1, lty = 2) ### varianza de una variable estandarizada

plot(log(eig.w$values), type = "b", xlab = "Componente", ylab = "log(valor propio)",
     main = "Diagrama log-eigenvalor")

Z <- scale(W) %*% A ### puntajes de las componentes
plot(Z[, 1], Z[, 2], col = bike$Seasons, xlab = "y1", ylab = "y2",
     main = "Horas sobre las dos primeras componentes")
legend("bottomleft", levels(bike$Seasons), col = 1:4, pch = 1)

err <- rep(0, 8)

for (q in 1:8) {
    R.q <- A[, 1:q, drop = FALSE] %*% diag(eig.w$values[1:q], q) %*% t(A[, 1:q, drop = FALSE]) ### aproximacion de rango q
    err[q] <- max(abs(R - R.q)) ### mayor diferencia con R
}

round(err, 4)


# === 3. Regresión lineal simple: Bikes ~ Temperature ===
lm.fit <- lm(Bikes ~ Temperature, data = bike) ### ajuste usando una regresion lineal simple
summary(lm.fit)

confint(lm.fit) ### intervalos de confianza

### intervalos de confianza y de prediccion para 0, 15 y 30 grados
predict(lm.fit, data.frame(Temperature = c(0, 15, 30)), interval = "confidence")
predict(lm.fit, data.frame(Temperature = c(0, 15, 30)), interval = "prediction")

x <- bike$Temperature
y <- bike$Bikes
N <- length(y)

X <- cbind(1, x) ### matriz de diseno
beta <- solve(t(X)%*%X)%*%t(X)%*%y ### (X^T X)^-1 X^T y

x.bar=mean(x)

RSS=sum((y-X%*%beta)^2)
RSE=sqrt(RSS/(N-1-1))

B.0=sum(x^2)/N/sum((x-x.bar)^2)
B.1=1/sum((x-x.bar)^2)

se.0=RSE*sqrt(B.0) ### errores estandar
se.1=RSE*sqrt(B.1)

t.0=beta[1]/se.0 ### estadistico t
t.1=beta[2]/se.1

p.0=2*(1-pt(abs(t.0),N-2)) ### p-value
p.1=2*(1-pt(abs(t.1),N-2))

data.frame(beta = beta[, 1], SE = c(se.0, se.1), t = c(t.0, t.1), p = c(p.0, p.1))

RSE
1 - RSS/sum((y - mean(y))^2) ### R^2

options(repr.plot.width=10, repr.plot.height=7)
par(mfrow = c(1, 1), bg = "white")
plot(bike$Temperature, bike$Bikes, col = "gray",
     xlab = "Temperatura (°C)", ylab = "Bicicletas rentadas por hora",
     main = "Regresión lineal simple") ## grafica de Temperature vs. Bikes
abline(lm.fit, lwd = 3, col = "red") ### grafica de regresion lineal

options(repr.plot.width=12, repr.plot.height=12)
par(mfrow = c(2, 2), bg = "white")
plot(lm.fit) ### graficas de diagnostico

options(repr.plot.width=10, repr.plot.height=6)
par(mfrow = c(1, 1), bg = "white")
plot(hatvalues(lm.fit), ylab = "Leverage") ### leverage de cada observacion

i <- which.max(hatvalues(lm.fit)) ### observacion con mayor leverage
i
bike[i, ]

hatvalues(lm.fit)[i]
1/N + (x[i] - x.bar)^2 / sum((x - x.bar)^2) ### h_i = 1/n + (x_i - x.bar)^2 / Sxx


# === 4. Regresión lineal múltiple ===

# --- 4.1 Bikes ~ Temperature + Hour ---
lm.fit <- lm(Bikes ~ Temperature + Hour, data = bike)
summary(lm.fit)


# --- 4.2 Todas las variables ---
lm.fit <- lm(Bikes ~ ., data = bike)
summary(lm.fit)

### para accesar a valores especificos del ajuste
summary(lm.fit)$sigma      ### RSE
summary(lm.fit)$r.squared  ### R^2
summary(lm.fit)$fstatistic ### F

X <- model.matrix(lm.fit) ### matriz de diseno con las variables indicadoras
y <- bike$Bikes

beta <- solve(t(X)%*%X)%*%t(X)%*%y ### estimador de minimos cuadrados
RSE <- sqrt(sum((y - X%*%beta)^2) / (nrow(X) - ncol(X)))
se <- sqrt(diag(RSE^2 * solve(t(X)%*%X))) ### Var(beta) = sigma^2 (X^T X)^-1

data.frame(beta = round(beta[, 1], 4), SE = round(se, 4),
           beta.lm = round(coef(lm.fit), 4), SE.lm = round(summary(lm.fit)$coefficients[, 2], 4))

lm.fit1 <- lm(Bikes ~ . - Dew, data = bike) ### usando todos los predictores menos Dew
summary(lm.fit1)


# === 5. Variables indicadoras y término de interacción ===

# --- 5.1 Bikes ~ Temperature + Holiday ---
lm.fit <- lm(Bikes ~ Temperature + Holiday, data = bike)
summary(lm.fit)

confint(lm.fit) ## intervalos con el 95% de confianza

options(repr.plot.width=10, repr.plot.height=7)
par(mfrow = c(1, 1), bg = "white")
plot(bike$Temperature, bike$Bikes, col = "gray",
     xlab = "Temperatura (°C)", ylab = "Bicicletas rentadas por hora")
abline(coef(lm.fit)[1], coef(lm.fit)[2], lwd = 3, col = "red")
abline(coef(lm.fit)[1]+coef(lm.fit)[3], coef(lm.fit)[2], lwd = 3, col = "blue")

legend("topleft", legend=c("Holiday", "No Holiday"),
       col=c("blue", "red"), lty=1, lwd=3, cex=1.2)


# --- 5.2 Bikes ~ Temperature * Seasons ---
lm.fit <- lm(Bikes ~ Temperature*Seasons, data = bike)
summary(lm.fit)

confint(lm.fit)

b <- coef(lm.fit)

options(repr.plot.width=10, repr.plot.height=7)
par(mfrow = c(1, 1), bg = "white")
plot(bike$Temperature, bike$Bikes, col = "gray",
     xlab = "Temperatura (°C)", ylab = "Bicicletas rentadas por hora")
abline(b[1], b[2], lwd = 3, col = 1)               ### Winter
abline(b[1]+b[3], b[2]+b[6], lwd = 3, col = 2)     ### Spring
abline(b[1]+b[4], b[2]+b[7], lwd = 3, col = 3)     ### Summer
abline(b[1]+b[5], b[2]+b[8], lwd = 3, col = 4)     ### Autumn

legend("topleft", legend=levels(bike$Seasons), col=1:4, lty=1, lwd=3, cex=1.2)

data.frame(intercept = c(b[1], b[1]+b[3], b[1]+b[4], b[1]+b[5]),
           pendiente = c(b[2], b[2]+b[6], b[2]+b[7], b[2]+b[8]),
           row.names = levels(bike$Seasons))

options(repr.plot.width=12, repr.plot.height=12)
par(mfrow = c(2, 2), bg = "white")
plot(lm.fit)


# === 6. Mínimos cuadrados con pesos ===
lm.fit <- lm(Bikes ~ Temperature + Hour, data = bike)

options(repr.plot.width=10, repr.plot.height=6)
par(mfrow = c(1, 1), bg = "white")
plot(fitted(lm.fit), resid(lm.fit), xlab='Ajuste', ylab='Residuos', col = "gray") ### ajuste vs residuos
abline(0,0)

aux <- lm(abs(lm.fit$residuals) ~ lm.fit$fitted.values) ### |e| como funcion del ajuste
coef(aux)
range(aux$fitted.values)

pesos <- 1 / aux$fitted.values^2

lm.wls <- lm(Bikes ~ Temperature + Hour, data = bike, weights = pesos)
summary(lm.wls)

data.frame(OLS = coef(lm.fit), WLS = coef(lm.wls))

options(repr.plot.width=18, repr.plot.height=12)
par(mfrow = c(2, 4), bg = "white")
plot(lm.fit, main = "OLS")
plot(lm.wls, main = "WLS")


# --- Errores correlacionados ---
lm.fit <- lm(Bikes ~ ., data = bike) ### modelo de la seccion 4.2
e <- resid(lm.fit)
seguida <- diff(tiempo) == 1 ### pares de horas consecutivas

options(repr.plot.width=8, repr.plot.height=7)
par(mfrow = c(1, 1), bg = "white")
plot(e[-length(e)][seguida], e[-1][seguida], col = "gray",
     xlab = "Residuo de la hora anterior", ylab = "Residuo de la hora")

cor(e[-length(e)][seguida], e[-1][seguida]) ### correlacion entre residuos de horas seguidas

### si Var(e) no es sigma^2 I: Var(beta) = (X^T X)^-1 X^T Var(e) X (X^T X)^-1
### Var(e) se estima con los residuos: errores correlacionados dentro de cada dia e independientes entre dias
var.dia <- function(fit) {
    X <- model.matrix(fit)
    e <- resid(fit)
    XtX.inv <- solve(t(X) %*% X)
    S <- rowsum(X * e, dia) ### suma de x_i e_i en cada dia
    se <- sqrt(diag(XtX.inv %*% t(S) %*% S %*% XtX.inv))
    p <- 2*(1 - pt(abs(coef(fit)/se), length(unique(dia)) - 1))
    round(data.frame(beta = coef(fit), SE = summary(fit)$coefficients[, 2], SE.dia = se,
                     p.value = summary(fit)$coefficients[, 4], p.dia = p), 4)
}

var.dia(lm.fit)


# === 7. Temperatura: transformación no lineal, polinomios y splines ===
lm.fit0 <- lm(Bikes ~ Temperature, data = bike)
lm.fit <- lm(Bikes ~ Temperature + I(Temperature^2), data = bike)
summary(lm.fit)

anova(lm.fit0, lm.fit)

var.dia(lm.fit) ### p-values con errores correlacionados por dia

lm.fit2 <- lm(Bikes ~ Temperature + I(Temperature^2) + I(Temperature^3), data = bike)
summary(lm.fit2)

lm.fit3 <- lm(Bikes ~ poly(Temperature, 5, raw=TRUE), data = bike)
summary(lm.fit3)

anova(lm.fit, lm.fit2, lm.fit3)

minls = min(bike$Temperature)
maxls = max(bike$Temperature)
x <- seq(from=minls, to=maxls, by=0.1) ### crear secuencia para Temperature
y2 <- coef(lm.fit)[1] + coef(lm.fit)[2]*x + coef(lm.fit)[3]*x^2
y3 <- coef(lm.fit2)[1] + coef(lm.fit2)[2]*x + coef(lm.fit2)[3]*x^2 + coef(lm.fit2)[4]*x^3
y5 <- coef(lm.fit3)[1] + coef(lm.fit3)[2]*x + coef(lm.fit3)[3]*x^2 + coef(lm.fit3)[4]*x^3 + coef(lm.fit3)[5]*x^4 + coef(lm.fit3)[6]*x^5

options(repr.plot.width=10, repr.plot.height=7)
par(mfrow = c(1, 1), bg = "white")
plot(bike$Temperature, bike$Bikes, col = "gray", main = "Regresión polinomial con Temperature",
     xlab = "Temperatura (°C)", ylab = "Bicicletas rentadas por hora")
lines(x, y2, lwd=3, col="red")
lines(x, y3, lwd=3, col="blue")
lines(x, y5, lwd=3, col="magenta")

legend("topleft",lty=1,lwd=3,c("d=2", "d=3", "d=5"),col=c("red","blue","magenta"))

x[which.max(y3)] ### temperatura con la mayor demanda segun d=3
max(y3)
x[which.max(y5)] ### temperatura con la mayor demanda segun d=5
max(y5)


# --- Grado del polinomio con validación cruzada ---
### LOOCV con la formula CV = (1/n) sum ((y_i - y_hat_i) / (1 - h_i))^2
cv.error <- rep(0, 10)

for (i in 1:10) {
  lm.fit <- lm(Bikes ~ poly(Temperature, i), data = bike)
  h <- hatvalues(lm.fit)
  cv.error[i] <- mean(((bike$Bikes - fitted(lm.fit)) / (1 - h))^2) ### guardar error
}

cv.error

### comprobacion de la formula contra cv.glm en 1000 horas al azar
set.seed(1)
sub <- bike[sample(1:nrow(bike), 1000), ]

glm.fit <- glm(Bikes ~ poly(Temperature, 3), data = sub)
cv.glm(sub, glm.fit)$delta[1] ### LOOCV de cv.glm

lm.sub <- lm(Bikes ~ poly(Temperature, 3), data = sub)
mean(((sub$Bikes - fitted(lm.sub)) / (1 - hatvalues(lm.sub)))^2) ### LOOCV con la formula

### validacion cruzada con 10 grupos formados por dias completos
cv.error.dia <- rep(0, 10)

for (i in 1:10) {
  for (j in 1:10) {
    fit <- lm(Bikes ~ poly(Temperature, i), data = bike[folds.dia != j, ])
    pred <- predict(fit, bike[folds.dia == j, ])
    cv.error.dia[i] <- cv.error.dia[i] + sum((bike$Bikes[folds.dia == j] - pred)^2) / nrow(bike) ### MSE
  }
}

cv.error.dia

options(repr.plot.width=10, repr.plot.height=6)
par(mfrow = c(1, 1), bg = "white")
plot(cv.error, type='b', col='blue', xlab = "Grado del polinomio", ylab = "MSE de validación cruzada",
     ylim = range(c(cv.error, cv.error.dia)))
lines(cv.error.dia, type='b', col='red')
legend("topright", lty=1, c("LOOCV", "10 grupos por día"), col=c("blue", "red"))

which.min(cv.error)
which.min(cv.error.dia)


# --- Splines ---
quantile(bike$Temperature, c(0.25, 0.5, 0.75)) ### nodos en los cuartiles

templims <- range(bike$Temperature)
temp.grid <- seq(from = templims[1], to = templims[2], by = 0.1)

fit <- lm(Bikes ~ bs(Temperature, knots = c(3, 13.5, 22.7)), data = bike)
pred <- predict(fit, newdata = list(Temperature = temp.grid), se = T) ### incluye el calculo de los errores estandar

options(repr.plot.width=10, repr.plot.height=7)
par(mfrow = c(1, 1), bg = "white")
plot(bike$Temperature, bike$Bikes, col = "gray", main = "Spline cúbico con Temperature",
     xlab = "Temperatura (°C)", ylab = "Bicicletas rentadas por hora")
lines(temp.grid, pred$fit, lwd = 2)
lines(temp.grid, pred$fit + 2 * pred$se, lty = "dashed")
lines(temp.grid, pred$fit - 2 * pred$se, lty = "dashed")

legend("topleft",lty=c(1,2),c("fit", "conf. bands"))

temp.grid[which.max(pred$fit)]
max(pred$fit)
summary(fit)$r.squared

options(repr.plot.width=10, repr.plot.height=7)
par(mfrow = c(1, 1), bg = "white")
plot(bike$Temperature, bike$Bikes, cex = .5, col = "darkgrey",
     xlab = "Temperatura (°C)", ylab = "Bicicletas rentadas por hora")
title("Smoothing Spline")

fit <- smooth.spline(bike$Temperature, bike$Bikes, df = 5) ### 5 grados de libertad
fit2 <- smooth.spline(bike$Temperature, bike$Bikes) ### df elegidos con validacion cruzada generalizada (GCV)
fit2$df
fit2$lambda

lines(fit, col = "red", lwd = 2)
lines(fit2, col = "blue", lwd = 2)

legend("topleft", legend = c("5 DF", paste0(round(fit2$df, 1), " DF (GCV)")),
    col = c("red", "blue"), lty = 1, lwd = 2, cex = .8)


# --- Ridge con kernel gaussiano ---
set.seed(1)
s <- sample(1:nrow(bike), 1000) ### 1000 horas al azar, K es de n x n
xk <- bike$Temperature[s]
yk <- bike$Bikes[s]
nk <- length(yk)

k.gauss <- function(a, b, sigma) exp(-outer(a, b, "-")^2 / (2*sigma^2)) ### kernel gaussiano

gcv <- function(sigma, lambda) {
    K <- k.gauss(xk, xk, sigma)
    S <- K %*% solve(K + lambda*diag(nk)) ### y.hat = S y
    mean((yk - S%*%yk)^2) / (1 - sum(diag(S))/nk)^2 ### GCV
}

sigmas <- c(5, 10, 20, 40)
lambdas <- c(0.01, 0.1, 1, 10)
G <- outer(sigmas, lambdas, Vectorize(gcv))
dimnames(G) <- list(sigma = sigmas, lambda = lambdas)
round(G)

best <- which(G == min(G), arr.ind = TRUE)
sigma <- sigmas[best[1]]
lambda <- lambdas[best[2]]

K <- k.gauss(xk, xk, sigma)
alpha <- solve(K + lambda*diag(nk), yk) ### alpha = (K + lambda I)^-1 y
sum(diag(K %*% solve(K + lambda*diag(nk)))) ### tr(S), grados de libertad efectivos
y.kernel <- k.gauss(temp.grid, xk, sigma) %*% alpha ### y(x) = sum alpha_i k(x, x_i)
spline.fit <- lm(Bikes ~ bs(Temperature, knots = c(3, 13.5, 22.7)), data = bike)

options(repr.plot.width=10, repr.plot.height=7)
par(mfrow = c(1, 1), bg = "white")
plot(bike$Temperature, bike$Bikes, col = "gray", main = "Ridge con kernel gaussiano",
     xlab = "Temperatura (°C)", ylab = "Bicicletas rentadas por hora")
lines(temp.grid, y.kernel, lwd = 3, col = "red")
lines(temp.grid, predict(spline.fit, newdata = list(Temperature = temp.grid)), lwd = 3, lty = 2)
legend("topleft", lty = c(1, 2), lwd = 3, col = c("red", "black"),
       c(paste0("kernel (sigma = ", sigma, ", lambda = ", lambda, ")"), "spline cúbico"))

temp.grid[which.max(y.kernel)] ### temperatura con mayor demanda
max(y.kernel)


# === 8. La hora del día: bases de expansión ===
media.hora <- tapply(bike$Bikes, bike$Hour, mean) ### promedio de rentas en cada hora
round(media.hora)

lm.fit <- lm(Bikes ~ Hour + I(Hour^2), data = bike)
lm.fit2 <- lm(Bikes ~ Hour + I(Hour^2) + I(Hour^3), data = bike)
lm.fit3 <- lm(Bikes ~ poly(Hour, 5, raw=TRUE), data = bike)

summary(lm.fit)$r.squared
summary(lm.fit2)$r.squared
summary(lm.fit3)$r.squared

x <- seq(from=0, to=23, by=0.1)
y2 <- coef(lm.fit)[1] + coef(lm.fit)[2]*x + coef(lm.fit)[3]*x^2
y3 <- coef(lm.fit2)[1] + coef(lm.fit2)[2]*x + coef(lm.fit2)[3]*x^2 + coef(lm.fit2)[4]*x^3
y5 <- coef(lm.fit3)[1] + coef(lm.fit3)[2]*x + coef(lm.fit3)[3]*x^2 + coef(lm.fit3)[4]*x^3 + coef(lm.fit3)[5]*x^4 + coef(lm.fit3)[6]*x^5

options(repr.plot.width=10, repr.plot.height=7)
par(mfrow = c(1, 1), bg = "white")
plot(bike$Hour, bike$Bikes, col = "gray", main = "Regresión polinomial con Hour",
     xlab = "Hora", ylab = "Bicicletas rentadas por hora")
points(0:23, media.hora, pch = 19)
lines(x, y2, lwd=3, col="red")
lines(x, y3, lwd=3, col="blue")
lines(x, y5, lwd=3, col="magenta")

legend("topleft",lty=1,lwd=3,c("d=2", "d=3", "d=5"),col=c("red","blue","magenta"))


# --- Base de Fourier ---
w <- 2*pi*bike$Hour/24 ### la hora como angulo: 24 horas = una vuelta
y <- bike$Bikes

K.set <- c(1, 3, 5)
col.set <- c("red", "blue", "magenta")
r2 <- rep(0, 3)

options(repr.plot.width=10, repr.plot.height=7)
par(mfrow = c(1, 1), bg = "white")
plot(bike$Hour, bike$Bikes, col = "gray", main = "Base de Fourier para Hour",
     xlab = "Hora", ylab = "Bicicletas rentadas por hora")
points(0:23, media.hora, pch = 19)

for (i in 1:3) {
    K <- K.set[i]
    X <- matrix(1, nrow = length(w), ncol = 1)
    for (k in 1:K)
        X <- cbind(X, cos(k*w), sin(k*w)) ### base 1, cos(kw), sin(kw)

    beta <- solve(t(X)%*%X)%*%t(X)%*%y ### estimacion de beta
    r2[i] <- 1 - sum((y - X%*%beta)^2) / sum((y - mean(y))^2)
    cat("K =", K, " primer armonico:", round(beta[2:3], 2), "\n")

    f <- function(h) {
        S <- beta[1]
        for (k in 1:K)
            S <- S + beta[2*k]*cos(2*pi*k*h/24) + beta[2*k+1]*sin(2*pi*k*h/24)
        return(S)
    }
    curve(f(x), 0, 23, lwd = 3, col = col.set[i], add = TRUE)
}

legend("topleft", lty=1, lwd=3, paste0("K=", K.set), col=col.set)

r2
round(beta, 2) ### coeficientes con K = 5

1 - sum((y - media.hora[bike$Hour + 1])^2) / sum((y - mean(y))^2) ### R^2 usando el promedio de cada hora


# --- Spline cúbico ---
knots <- c(5, 7, 8, 9, 10, 17, 18, 19) ### nodos alrededor de los picos de las 8 y las 18 horas
x <- bike$Hour
K <- length(knots)

X <- matrix(nrow = length(x), ncol = K + 4)
X[, 1] <- 1
X[, 2] <- x
X[, 3] <- x^2
X[, 4] <- x^3
for (j in 1:K)
    X[, j+4] <- pmax((x - knots[j])^3, 0) ### base truncada (x - k_j)^3_+

beta <- solve(t(X)%*%X)%*%t(X)%*%y ### estimacion de beta
round(beta, 3)

fit <- lm(Bikes ~ bs(Hour, knots = knots), data = bike)
max(abs(X%*%beta - fitted(fit))) ### mismo ajuste con la base de bs
summary(fit)$r.squared

hour.grid <- seq(from = 0, to = 23, by = 0.1)
pred <- predict(fit, newdata = list(Hour = hour.grid), se = T)

options(repr.plot.width=10, repr.plot.height=7)
par(mfrow = c(1, 1), bg = "white")
plot(bike$Hour, bike$Bikes, col = "gray", main = "Spline cúbico con Hour",
     xlab = "Hora", ylab = "Bicicletas rentadas por hora")
points(0:23, media.hora, pch = 19)
lines(hour.grid, pred$fit, lwd = 2, col = "red")
lines(hour.grid, pred$fit + 2 * pred$se, lty = "dashed")
lines(hour.grid, pred$fit - 2 * pred$se, lty = "dashed")
abline(v = knots, lty = 3, col = "blue")

legend("topleft",lty=c(1,2,3),col=c("red","black","blue"),c("fit", "conf. bands", "nodos"))

options(repr.plot.width=12, repr.plot.height=12)
par(mfrow = c(2, 2), bg = "white")
plot(fit)


# === 9. Selección de variables ===
w <- 2*pi*bike$Hour/24

bike2 <- bike[, -2] ### Hour se sustituye por su base de Fourier con K = 5
for (k in 1:5) {
    bike2[[paste0("cos", k)]] <- cos(k*w)
    bike2[[paste0("sin", k)]] <- sin(k*w)
}

names(bike2)


# --- 9.1 Mejor subconjunto ---
regfit.full <- regsubsets(Bikes ~ ., data = bike2, nvmax = 22)
reg.summary <- summary(regfit.full)

options(repr.matrix.max.cols = 25) ### mostrar todas las columnas
reg.summary$outmat

round(reg.summary$rsq, 4)

options(repr.plot.width=18, repr.plot.height=6)
par(mfrow = c(1, 3), bg = "white")

plot(reg.summary$adjr2, xlab = "N° de variables", ylab = "Adjusted RSq", type = "l")
k.adjr2 <- which.max(reg.summary$adjr2) ### indice del maximo para adj R^2
points(k.adjr2, reg.summary$adjr2[k.adjr2], col = "red", cex = 2, pch = 20)

plot(reg.summary$cp, xlab = "N° de variables", ylab = "Cp", type = "l")
k.cp <- which.min(reg.summary$cp)
points(k.cp, reg.summary$cp[k.cp], col = "red", cex = 2, pch = 20)

plot(reg.summary$bic, xlab = "N° de variables", ylab = "BIC", type = "l")
k.bic <- which.min(reg.summary$bic)
points(k.bic, reg.summary$bic[k.bic], col = "red", cex = 2, pch = 20)

k.adjr2
k.cp
k.bic

options(repr.plot.width=12, repr.plot.height=8)
par(mfrow = c(1, 1), bg = "white")
plot(regfit.full, scale = "bic")

coef(regfit.full, min(k.adjr2, k.cp, k.bic)) ### modelo con el menor numero de variables


# --- 9.2 Selección delantera y eliminación posterior ---
regfit.fwd <- regsubsets(Bikes ~ ., data = bike2, nvmax = 22, method = "forward")  ### seleccion delantera
regfit.bwd <- regsubsets(Bikes ~ ., data = bike2, nvmax = 22, method = "backward") ### eliminacion posterior

for (i in 1:8) {
    cat("Variables:", i, "\n")
    cat("  mejor:    ", names(coef(regfit.full, i))[-1], "\n")
    cat("  delantera:", names(coef(regfit.fwd, i))[-1], "\n")
    cat("  posterior:", names(coef(regfit.bwd, i))[-1], "\n")
}


# --- 9.3 Selección con validación cruzada ---
k <- 10
n <- nrow(bike2)

set.seed(1) ### para crear resultados reproducibles

folds <- folds.dia ### grupos formados por dias completos
cv.errors <- matrix(NA, k, 22,
    dimnames = list(NULL, paste(1:22)))

for (j in 1:k) {
  ### crear ajuste del set de entrenamiento
  best.fit <- regsubsets(Bikes ~ .,
       data = bike2[folds != j, ],
       nvmax = 22)

  for (i in 1:22) {
      test.mat <- model.matrix(Bikes ~ ., data = bike2[folds == j, ]) ### matriz X de los datos de prueba
      coefi <- coef(best.fit, id = i)  ### coeficientes encontrados para el ajuste i
      pred <- test.mat[, names(coefi)] %*% coefi  ### prediccion del ajuste (beta1*x1 + beta2*x2 + ...)
      cv.errors[j, i] <- mean((bike2$Bikes[folds == j] - pred)^2) ### MSE
  }
}

mean.cv.errors <- apply(cv.errors, 2, mean)
round(mean.cv.errors)

options(repr.plot.width=10, repr.plot.height=6)
par(mfrow = c(1, 1), bg = "white")
plot(mean.cv.errors, type = "b", xlab = "N° de variables", ylab = "MSE de validación cruzada")
points(which.min(mean.cv.errors), min(mean.cv.errors), col = "red", cex = 2, pch = 20)

which.min(mean.cv.errors)

coef(regfit.full, which.min(mean.cv.errors))


# === 10. Regresión ridge ===
x <- model.matrix(Bikes ~ ., bike2)[, -1] ### matriz de datos con variables cualitativas numericas
y <- as.numeric(bike2$Bikes)

grid <- 10^seq(10, -2, length = 100) ### rango de lambda
ridge.mod <- glmnet(x, y, alpha = 0, lambda = grid) ### regresion ridge

dim(coef(ridge.mod))

ridge.mod$lambda[50] ### valor de lambda
round(coef(ridge.mod)[, 50], 4)
sqrt(sum(coef(ridge.mod)[-1, 50]^2)) ### norma l2

ridge.mod$lambda[70] ### valor de lambda
round(coef(ridge.mod)[, 70], 4)
sqrt(sum(coef(ridge.mod)[-1, 70]^2)) ### norma l2

set.seed(1) ### semilla para generar numeros aleatorios

dias.train <- sample(unique(dia), length(unique(dia)) / 2) ### la mitad de los dias para entrenar
train <- which(dia %in% dias.train)
test <- (-train) ### invertir indices de entrenamiento
y.test <- y[test]

ridge.mod <- glmnet(x[train, ], y[train], alpha = 0, lambda = grid, thresh = 1e-12)

cv.out <- cv.glmnet(x[train,], y[train], alpha = 0, standardize = TRUE, foldid = folds.dia[train]) ### grupos por dia

options(repr.plot.width=16, repr.plot.height=7)
par(mfrow = c(1, 2), bg = "white")
plot(cv.out, sign.lambda = 1, xlab = "log(λ)", ylab = "MSE")
plot(cv.out$glmnet.fit, xvar="lambda")
legend("bottomright", lwd = 1, col = 1:22, legend = colnames(x), cex = .7)

bestlam <- cv.out$lambda.min
cat(paste0("min_lambda: ", bestlam, "\n"))
cat(paste0("MSE: ", cv.out$cvm[cv.out$lambda == bestlam]))

ridge.pred <- predict(ridge.mod, s = bestlam, newx = x[test, ]) ### ajuste con lambda optimo
mse.ridge <- mean((ridge.pred - y.test)^2)
mse.ridge

ridge.pred <- predict(ridge.mod, s = 0, newx = x[test, ], ### lambda = 0 equivale a OLS
    exact = T, x = x[train, ], y = y[train])
mse.ols <- mean((ridge.pred - y.test)^2)
mse.ols

mse.media <- mean((mean(y[train]) - y.test)^2) ### MSE usando solo la media
mse.media


# === 11. LASSO ===

# --- 11.1 LASSO con descenso por coordenadas ---
soft.th=function(lambda,x) ### funcion S(z)
    sign(x)*pmax(abs(x)-lambda,0)

options(repr.plot.width=8, repr.plot.height=6)
par(mfrow = c(1, 1), bg = "white")
curve(soft.th(5,x),-10,10, main="soft.th(lambda,x)")
segments(-5,-4,-5,4, lty=5, col="blue")
segments(5,-4,5,4, lty=5, col="blue")
text(-0.2,1,"lambda=5",cex=1.5)

lasso=function(X, y, lambda=0){
    X=as.matrix(X)
    X=scale(X) ### escalar datos con x'=(x-avg(x))/sd(x)
    p=ncol(X)  ### numero de variables del dataset
    n=length(y)
    X.bar=array(dim=p)

    ### centrar variables predictoras y respuesta con su media
    for(j in 1:p){
        X.bar[j]=mean(X[,j])
        X[,j]=X[,j]-X.bar[j]
    }
    y.bar=mean(y)
    y=y-y.bar

    eps=1
    beta=array(0, dim=p)
    beta.old=array(0, dim=p)

    ### iterar proceso hasta que se rebase el umbral de epsilon
    while(eps>0.001){
        for(j in 1:p){
            r= y-X[,-j]%*%beta[-j] ### calcular residuos para determinar s_j con k diferente de j
            beta[j]= soft.th(lambda,sum(r*X[,j])/n)
        }
        eps=max(abs(beta-beta.old))
        beta.old=beta ### actualizar beta
    }

    beta.0 = y.bar-sum(X.bar*beta) ### calcular intercept
    return(list(beta=beta, beta.0=beta.0)) ### dataframe con coeficientes
}

x.w <- bike[, c("Temperature", "Humidity", "Wind", "Visibility", "Dew", "Solar", "Rainfall", "Snowfall")]
y.w <- bike$Bikes
p <- ncol(x.w)

lambda.seq <- seq(0, 400, 2)
coef.seq <- NULL
for (lambda in lambda.seq)
    coef.seq <- rbind(coef.seq, lasso(x.w, y.w, lambda)$beta) ### un renglon por cada lambda

options(repr.plot.width=12, repr.plot.height=7)
par(mfrow = c(1, 1), bg = "white")
plot(lambda.seq, coef.seq[, 1], xlim = c(0, 400), ylim = range(coef.seq),
     xlab = "lambda", ylab = "beta", main = "Coeficientes para cada lambda", type = "l", col = "white")
for (j in 1:p)
    lines(lambda.seq, coef.seq[, j], col = j, lwd = 2)
abline(h = 0, lty = 3)
legend("topright", legend = names(x.w), col = 1:p, lwd = 2, cex = .9)

round(lasso(x.w, y.w, 0)$beta, 2) ### lambda = 0, minimos cuadrados con variables estandarizadas
round(lasso(x.w, y.w, 50)$beta, 2)
round(lasso(x.w, y.w, 150)$beta, 2)

round(lasso(x.w, y.w, 250)$beta, 2)


# --- 11.2 LASSO con glmnet ---
lasso.mod <- glmnet(x[train, ], y[train], alpha = 1, lambda = grid)

set.seed(1)
cv.out <- cv.glmnet(x[train, ], y[train], alpha = 1, foldid = folds.dia[train]) ### grupos por dia

options(repr.plot.width=16, repr.plot.height=7)
par(mfrow = c(1, 2), bg = "white")
plot(cv.out, sign.lambda = 1, xlab = "log(λ)", ylab = "MSE") ### MSE contra log(lambda)
plot(cv.out$glmnet.fit, xvar = "lambda")
legend("bottomright", lwd = 1, col = 1:22, legend = colnames(x), cex = .7)

bestlam <- cv.out$lambda.min
cat(paste0("min_lambda: ", bestlam, "\n"))
cat(paste0("MSE: ", cv.out$cvm[cv.out$lambda == bestlam], "\n"))

lasso.pred <- predict(lasso.mod, s = bestlam, newx = x[test, ])
mse.lasso <- mean((lasso.pred - y.test)^2)
mse.lasso

lasso.pred <- predict(lasso.mod, s = cv.out$lambda.1se, newx = x[test, ]) ### lambda a un error estandar del minimo
mse.lasso.1se <- mean((lasso.pred - y.test)^2)
mse.lasso.1se

out <- glmnet(x, y, alpha = 1, lambda = grid) ### coeficientes con todos los dias y el lambda elegido

lasso.coef <- predict(out, type = "coefficients", s = bestlam)[1:23, ]

round(lasso.coef, 3)
lasso.coef[lasso.coef == 0] ### variables eliminadas
length(lasso.coef[lasso.coef != 0]) ### incluye intercept

lasso.coef.1se <- predict(out, type = "coefficients", s = cv.out$lambda.1se)[1:23, ]
cv.out$lambda.1se
round(lasso.coef.1se[lasso.coef.1se != 0], 3) ### modelo con lambda.1se

cor.y <- cor(x, y)[, 1] ### correlacion de cada predictora con Bikes

comp <- data.frame(cor.y = round(cor.y, 3),
                   coef.lasso = round(lasso.coef[-1], 3),
                   coef.1se = round(lasso.coef.1se[-1], 3))
comp[order(-abs(comp$cor.y)), ] ### ordenar por correlacion


# === 12. Garrote no negativo y LASSO adaptativo ===
x.train <- x[train,]
y.train <- y[train]

x.test <- x[test,]

### garrote no negativo con minimos cuadrados como estimador inicial
set.seed(1)
nng.out <- cv.nnGarrote(x.train, y.train, intercept=TRUE,
                        initial.model="LS",
                        lambda.nng=NULL, lambda.initial=NULL, alpha=0,
                        nfolds=5)
nng.predictions <- predict(nng.out, newx=x.test)
mse.nng <- mean((nng.predictions-y.test)^2)
mse.nng

nng.coef <- coef(nng.out)
round(nng.coef, 3)
sum(nng.coef[-1] != 0) ### variables que quedan

theta <- nng.coef[-1] / coef(lm(y.train ~ x.train))[-1] ### factor del garrote para cada variable
round(theta, 2)
range(theta)

### ridge para obtener los pesos del LASSO adaptativo
set.seed(1)
ridge_cv <- cv.glmnet(x = x[train,], y = y[train],
                      type.measure = "mse",
                      foldid = folds.dia[train],
                      alpha = 0)

ridge_coef <- as.numeric(coef(ridge_cv, s = ridge_cv$lambda.min))[-1] ### sin intercept
ridge_coef <- ridge_coef * apply(x[train,], 2, sd) ### coeficientes en la escala estandarizada, que es la que penaliza glmnet
pesos.al <- 1 / abs(ridge_coef) ### penalty.factor
names(pesos.al) <- colnames(x)
round(pesos.al, 4)

alasso <- glmnet(x = x[train,], y = y[train], alpha = 1, penalty.factor = pesos.al)

set.seed(1)
alasso_cv <- cv.glmnet(x = x[train,], y = y[train],
                       type.measure = "mse",
                       foldid = folds.dia[train],
                       alpha = 1,
                       penalty.factor = pesos.al,
                       keep = TRUE)

options(repr.plot.width=16, repr.plot.height=7)
par(mfrow = c(1, 2), bg = "white")
plot(alasso_cv, sign.lambda = 1, xlab = "log(λ)", ylab = "MSE")
plot(alasso, xvar = "lambda")

bestlam.al <- alasso_cv$lambda.min
bestlam.al

alasso_pred <- predict(alasso_cv, s = bestlam.al, newx = x[test,])
mse.alasso <- mean((alasso_pred - y.test)^2)
mse.alasso

alasso_coef <- predict(alasso_cv, type = "coefficients", s = bestlam.al)[1:23, ]
round(alasso_coef, 3)
length(alasso_coef[alasso_coef != 0]) ### incluye intercept


# === 13. Regresión de Poisson ===
d.train <- bike2[train, ] ### mismos dias de entrenamiento y prueba que en ridge y LASSO
d.test <- bike2[test, ]

ols.fit <- lm(Bikes ~ ., data = d.train)
pois.fit <- glm(Bikes ~ ., data = d.train, family = poisson)

pred.ols <- predict(ols.fit, d.test)
pred.pois <- predict(pois.fit, d.test, type = "response") ### type = "response" predice con la exponencial
mse.pois <- mean((pred.pois - y.test)^2)
mse.pois

sum(pred.ols < 0) ### horas de prueba con prediccion negativa
sum(pred.pois < 0)
table(bike$Hour[test][pred.ols < 0]) ### a que hora pasan

options(repr.plot.width=8, repr.plot.height=7)
par(mfrow = c(1, 1), bg = "white")
plot(pred.ols, pred.pois, col = "gray", xlab = "Predicción de mínimos cuadrados", ylab = "Predicción de Poisson")
abline(0, 1, col = 2, lwd = 3)
abline(v = 0, lty = 2)

### grado de la temperatura con validacion cruzada por dias (solo con los dias de entrenamiento)
folds.train <- folds.dia[train]
cv.pois <- rep(0, 4)

for (g in 1:4) {
  for (j in 1:10) {
    fit <- glm(Bikes ~ . - Temperature + poly(Temperature, g), data = d.train[folds.train != j, ], family = poisson)
    pred <- predict(fit, d.train[folds.train == j, ], type = "response")
    cv.pois[g] <- cv.pois[g] + sum((d.train$Bikes[folds.train == j] - pred)^2) / nrow(d.train) ### MSE
  }
}

round(cv.pois)
which.min(cv.pois)

options(repr.plot.width=8, repr.plot.height=6)
par(mfrow = c(1, 1), bg = "white")
plot(1:4, cv.pois, type = "b", xlab = "Grado del polinomio de la temperatura", ylab = "MSE de validación cruzada")
points(which.min(cv.pois), min(cv.pois), col = "red", cex = 2, pch = 20)

pois.final <- glm(Bikes ~ . - Temperature + poly(Temperature, 3), data = d.train, family = poisson)
pred.final <- predict(pois.final, d.test, type = "response")
mse.pois3 <- mean((pred.final - y.test)^2)
mse.pois3

### efecto multiplicativo de cada variable: exp(beta)
round(exp(coef(pois.final)[c("Humidity", "Wind", "Solar", "Rainfall", "Snowfall",
                             "SeasonsSpring", "SeasonsSummer", "SeasonsAutumn", "HolidayHoliday")]), 3)

### promedio por hora en los dias de prueba: real, minimos cuadrados y Poisson
hora <- bike$Hour[test]
estacion <- bike$Seasons[test]
perfil <- function(e) {
    s <- estacion == e
    data.frame(real = tapply(y.test[s], hora[s], mean),
               mco = tapply(pred.ols[s], hora[s], mean),
               poisson = tapply(pred.final[s], hora[s], mean))
}
invierno <- perfil("Winter")
verano <- perfil("Summer")
round(invierno)
round(verano)

options(repr.plot.width=16, repr.plot.height=6)
par(mfrow = c(1, 2), bg = "white")
for (d in list(invierno, verano)) {
    matplot(0:23, d, type = "l", lty = c(1, 2, 1), lwd = 2, col = c("black", "gray", "darkgreen"),
            xlab = "Hora", ylab = "Bicicletas por hora (promedio)")
    abline(h = 0, lty = 3)
}
legend("topleft", c("real", "mínimos cuadrados", "Poisson"), lty = c(1, 2, 1), lwd = 2, col = c("black", "gray", "darkgreen"))

deviance(pois.final) / df.residual(pois.final) ### si es mucho mayor que 1 hay sobredispersion

mu <- fitted(pois.final)
grupo <- cut(mu, quantile(mu, 0:10/10), include.lowest = TRUE) ### 10 grupos segun la media ajustada
media <- tapply(d.train$Bikes, grupo, mean)
varianza <- tapply(d.train$Bikes, grupo, var)
round(data.frame(media, varianza, razon = varianza / media), 1)


# === 14. Comparación en días no vistos ===
mse <- c(mse.media, mse.ols, mse.ridge, mse.lasso, mse.lasso.1se, mse.alasso, mse.nng, mse.pois, mse.pois3)

data.frame(metodo = c("Media", "OLS", "Ridge", "LASSO", "LASSO (lambda.1se)", "LASSO adaptativo", "Garrote no negativo",
                      "Poisson", "Poisson, temperatura grado 3"),
           MSE = round(mse),
           raiz.MSE = round(sqrt(mse), 1),
           R2 = round(1 - mse / mse.media, 3), ### R^2 en los dias de prueba
           variables = c(0, 22, 22, sum(lasso.coef[-1] != 0), sum(lasso.coef.1se[-1] != 0),
                         sum(alasso_coef[-1] != 0), sum(nng.coef[-1] != 0), 22, 24))

### variables que usa cada modelo (1 = se queda)
v <- colnames(x)
data.frame(MCO = 1, ridge = 1,
           subconjunto = as.integer(v %in% names(coef(regfit.full, 20))),
           BIC = as.integer(v %in% names(coef(regfit.full, k.bic))),
           LASSO = as.integer(lasso.coef[-1] != 0),
           LASSO.1se = as.integer(lasso.coef.1se[-1] != 0),
           adaptativo = as.integer(alasso_coef[-1] != 0),
           garrote = as.integer(nng.coef[-1] != 0),
           Poisson = 1,
           row.names = v)


# === Conclusión ===
