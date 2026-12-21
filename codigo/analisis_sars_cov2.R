# DIANA LAURA DE LA TORRE TRUEBA | ANÁLISIS DE LA BIOLOGÍA COMPUTACIONAL
library(ggplot2)


# 1. Leer los archivos 
lineas_beta <- readLines("secuencias/betahumano.fasta")
lineas_delta <- readLines("secuencias/delta.fasta")
lineas_lambda <- readLines("secuencias/lambdacat.fasta")
lineas_omicron <- readLines("secuencias/omicronhumano.fasta")
lineas_gamma <- readLines("secuencias/secuenciagamma.fasta")

# 2. Filtro para que solo identifique los datos que contengan "A", "C", "G", "T"
filtrar_bases_validas <- function(secuencia) {
  secuencia <- toupper(secuencia)
  gsub("[^ATCGN]", "", secuencia)
}

# 3. Quitar encabezado (quitar líneas que empiecen con ">")
secuencia_beta <- paste(lineas_beta[!grepl("^>", lineas_beta)], collapse="") 
secuencia_delta <- paste(lineas_delta[!grepl("^>", lineas_delta)], collapse = "")
secuencia_lambda <- paste(lineas_lambda[!grepl("^>", lineas_lambda)], collapse="") 
secuencia_omicron <- paste(lineas_omicron[!grepl("^>", lineas_omicron)], collapse="") 
secuencia_gamma <- paste(lineas_gamma[!grepl("^>", lineas_gamma)], collapse="")

secuencia_beta <- filtrar_bases_validas(secuencia_beta)
secuencia_delta <- filtrar_bases_validas(secuencia_delta)
secuencia_lambda <- filtrar_bases_validas(secuencia_lambda)
secuencia_omicron <- filtrar_bases_validas(secuencia_omicron)
secuencia_gamma <- filtrar_bases_validas(secuencia_gamma)


# 4. Función para calcular la longitud de cada variante
largo_cadena_dna <- function(secuencia){
  return(sum(strsplit(secuencia, "")[[1]] %in% c("A", "T", "C", "G")))
}

# Calcular la longitud de cada variante
numero_beta <- largo_cadena_dna(secuencia_beta)
numero_delta <- largo_cadena_dna(secuencia_delta)
numero_lambda <- largo_cadena_dna(secuencia_lambda)
numero_omicron <- largo_cadena_dna(secuencia_omicron)
numero_gamma <- largo_cadena_dna(secuencia_gamma)
# Calcular la longitud de cada variante
numero_beta <- largo_cadena_dna(secuencia_beta)
numero_delta <- largo_cadena_dna(secuencia_delta)
numero_lambda <- largo_cadena_dna(secuencia_lambda)
numero_omicron <- largo_cadena_dna(secuencia_omicron)
numero_gamma <- largo_cadena_dna(secuencia_gamma)

# Mostrar en pantalla el resultado
cat("La longitud de la cadena de la secuencia Beta es", numero_beta, "\n")
cat("La longitud de la cadena de la secuencia de Delta es", numero_delta, "\n")
cat("La longitud de la cadena de la secuencia Lambda es", numero_lambda, "\n")
cat("La longitud de la cadena de la secuencia Omicron es", numero_omicron, "\n")
cat("La longitud de la cadena de la secuencia Gamma es", numero_gamma, "\n")
cat("Bases ambiguas en Beta:",
    sum(strsplit(secuencia_beta, "")[[1]] == "N"), "\n")

# 5. Función para separar la secuencia en letras individuales
letras_individuales <- function(secuencia){
  return(strsplit(secuencia, split = "")[[1]])
}
# Convierte en vector el texto de cada secuencia
individual_beta <- letras_individuales(secuencia_beta)
individual_delta <- letras_individuales(secuencia_delta)
individual_lambda <- letras_individuales(secuencia_lambda)
individual_omicron <- letras_individuales(secuencia_omicron)
individual_gamma <- letras_individuales(secuencia_gamma)

# 6. Contar bases 
# ☆ Función para contar A's
contar_A <- function(secuencia){
  return(sum(secuencia=="A"))
}
# Contar las A's de cada base 
a_beta <- contar_A(individual_beta)
a_delta <- contar_A(individual_delta)
a_lambda <- contar_A(individual_lambda)
a_omicron <- contar_A(individual_omicron)
a_gamma <- contar_A(individual_gamma)

# Mostrar en pantalla la cantidad de A's para cada secuencia 
cat("El número de bases 'A' en la secuencia Beta es de ", a_beta, "\n")
cat("El número de bases 'A' en la secuencia Delta es de ", a_delta, "\n")
cat("El número de bases 'A' en la secuencia Lambda es de ", a_lambda, "\n")
cat("El número de bases 'A' en la secuencia Omicron es de ", a_omicron, "\n")
cat("El número de bases 'A' en la secuencia Gamma es de ", a_gamma, "\n")

# ☆ Función para contar T's
contar_T <- function(secuencia){
  return(sum(secuencia=="T"))
}
# Contar las T's de cada base 
t_beta <- contar_T(individual_beta)
t_delta <- contar_T(individual_delta)
t_lambda <- contar_T(individual_lambda)
t_omicron <- contar_T(individual_omicron)
t_gamma <- contar_T(individual_gamma)

# Mostrar en pantalla la cantidad de T's para cada secuencia 
cat("El número de bases 'T' en la secuencia Beta es de ", t_beta, "\n")
cat("El número de bases 'T' en la secuencia Delta es de ", t_delta, "\n")
cat("El número de bases 'T' en la secuencia Lambda es de ", t_lambda, "\n")
cat("El número de bases 'T' en la secuencia Omicron es de ", t_omicron, "\n")
cat("El número de bases 'T' en la secuencia Gamma es de ", t_gamma, "\n")

# ☆ Función para contar C's
contar_C <- function(secuencia){
  return(sum(secuencia=="C"))
}
# Contar las C's de cada base 
c_beta <- contar_C(individual_beta)
c_delta <- contar_C(individual_delta)
c_lambda <- contar_C(individual_lambda)
c_omicron <- contar_C(individual_omicron)
c_gamma <- contar_C(individual_gamma)

# Mostrar en pantalla la cantidad de C's para cada secuencia 
cat("El número de bases 'C' en la secuencia Beta es de ", c_beta, "\n")
cat("El número de bases 'C' en la secuencia Delta es de ", c_delta, "\n")
cat("El número de bases 'C' en la secuencia Lambda es de ", c_lambda, "\n")
cat("El número de bases 'C' en la secuencia Omicron es de ", c_omicron, "\n")
cat("El número de bases 'C' en la secuencia Gamma es de ", c_gamma, "\n")

# ☆ Función para contar G's
contar_G <- function(secuencia){
  return(sum(secuencia=="G"))
}
# Contar las G's de cada base 
g_beta <- contar_G(individual_beta)
g_delta <- contar_G(individual_delta)
g_lambda <- contar_G(individual_lambda)
g_omicron <- contar_G(individual_omicron)
g_gamma <- contar_G(individual_gamma)

# Mostrar en pantalla la cantidad de G's para cada secuencia 
cat("El número de bases 'G' en la secuencia Beta es de ", g_beta, "\n")
cat("El número de bases 'G' en la secuencia Delta es de ", g_delta, "\n")
cat("El número de bases 'G' en la secuencia Lambda es de ", g_lambda, "\n")
cat("El número de bases 'G' en la secuencia Omicron es de ", g_omicron, "\n")
cat("El número de bases 'G' en la secuencia Gamma es de ", g_gamma, "\n")

# 7. Organizar datos en tabla
tabla <- data.frame(
  Variante = rep(c("Beta", "Delta", "Lambda", "Omicron", "Gamma"), each = 4),
  Base = rep(c("A", "T", "C", "G"), times =5),
  Conteo = c(
    a_beta, t_beta, c_beta, g_beta,
    a_delta, t_delta, c_delta, g_delta,
    a_lambda, t_lambda, c_lambda, g_lambda,
    a_omicron, t_omicron, c_omicron, g_omicron,
    a_gamma, t_gamma, c_gamma, g_gamma
  )
)
print(tabla)

# 8. Gráfica de composición de bases
# dataset
ggplot(tabla, aes(x= Variante, y = Conteo, fill = Base)) +
  geom_col(position = "dodge")+
  theme_minimal()+
  labs(title = "Composición de bases en cada variante")+
  scale_fill_manual(values= c(
    "A" = "#131c46",
    "T" = "#80c4f9", 
    "C" = "#3c4c8f", 
    "G" = "#3591d8"
                    ))

ggsave("resultados/composicion_bases.png", width = 10, height = 6)
# 9. % CG de cada variante
porcentaje_cg <- function(longitud, numerog, numeroc){
  return(((numerog + numeroc) / longitud) * 100)
}
porcentaje_cg_beta <- porcentaje_cg(numero_beta, g_beta, c_beta)
porcentaje_cg_delta <- porcentaje_cg(numero_delta, g_delta, c_delta)
porcentaje_cg_lambda <- porcentaje_cg(numero_lambda, g_lambda, c_lambda)
porcentaje_cg_omicron <- porcentaje_cg(numero_omicron, g_omicron, c_omicron)
porcentaje_cg_gamma <- porcentaje_cg(numero_gamma, g_gamma, c_gamma)
print(porcentaje_cg_beta)

# 10. Gráfica de % CG 
# ☆ Tabla % CG
tabla_cg <- data.frame(
  Variante = c("Beta", "Delta", "Lambda", "Omicron", "Gamma"),
  Bases = rep("CG", times = 5),
  Porcentaje = c(
    porcentaje_cg_beta,
    porcentaje_cg_delta,
    porcentaje_cg_lambda,
    porcentaje_cg_omicron,
    porcentaje_cg_gamma
  )
)
print(tabla_cg)
# ☆ Gráfica % CG
ggplot(tabla_cg, aes(x= Variante, y = Porcentaje , fill = Bases)) +
  geom_col(position = "dodge")+
  theme_minimal()+
  labs(title = "Composición de bases CG en cada variante")+
  scale_fill_manual(values= c(
    "CG" = "#3b5110"
  ))
ggsave("resultados/porcentaje_gc.png", width = 10, height = 6)

# 11- Secuencia contrasentido de cada variante

# ☆ Función para crear la cadena complementaria
complemento <- function(secuencia){
  secuencia <- chartr("ATCG", "TAGC", secuencia)
  return(secuencia)
}

# ☆ Función para invertir secuencia
reversa <- function(secuencia){
  return(paste(rev(strsplit(secuencia, "")[[1]]), collapse=""))
}

# ☆ Función para obtener la secuencia contrasentido completa
contrasentido <- function(secuencia){
  comp <- chartr("ATCG", "TAGC", secuencia)
  return(paste(rev(strsplit(comp, "")[[1]]), collapse=""))
}
# Aplicar a cada secuencia
anti_beta <- contrasentido(secuencia_beta)
anti_delta <- contrasentido(secuencia_delta)
anti_lambda <- contrasentido(secuencia_lambda)
anti_omicron <- contrasentido(secuencia_omicron)
anti_gamma <- contrasentido(secuencia_gamma)

# Mostrar en pantalla
print(anti_beta)
print(anti_delta)
print(anti_lambda)
print(anti_omicron)
print(anti_gamma)

# 12. Resultados en tabla final
tabla_final <- data.frame(
  Variante = c("Beta", "Delta", "Lambda", "Omicron", "Gamma"),
  Longitud = c(numero_beta, numero_delta, numero_lambda, numero_omicron, numero_gamma),
  A = c(a_beta, a_delta, a_lambda, a_omicron, a_gamma),
  T = c(t_beta, t_delta, t_lambda, t_omicron, t_gamma),
  C = c(c_beta, c_delta, c_lambda, c_omicron, c_gamma),
  G = c(g_beta, g_delta, g_lambda, g_omicron, g_gamma),
  Porcentaje_CG = c(
    porcentaje_cg_beta,
    porcentaje_cg_delta,
    porcentaje_cg_lambda,
    porcentaje_cg_omicron,
    porcentaje_cg_gamma
  )
)

# Mostrar tabla final
print(tabla_final)



