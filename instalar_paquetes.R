# Instala los paquetes que usa el proyecto.
# Uso: Rscript instalar_paquetes.R          (solo el script de R)
#      Rscript instalar_paquetes.R jupyter  (tambien el kernel de R para Jupyter)

paquetes <- c("glmnet", "leaps", "boot", "corrplot", "nnGarrote")

args <- commandArgs(trailingOnly = TRUE)
if ("jupyter" %in% args) paquetes <- c(paquetes, "IRkernel", "repr")

faltan <- paquetes[!paquetes %in% rownames(installed.packages())]
if (length(faltan) > 0) {
    install.packages(faltan, repos = "https://cloud.r-project.org")
} else {
    cat("Todos los paquetes ya estaban instalados.\n")
}

if ("jupyter" %in% args) IRkernel::installspec() ### registra el kernel de R en Jupyter

for (p in paquetes) cat(sprintf("%-10s %s\n", p, as.character(packageVersion(p))))
