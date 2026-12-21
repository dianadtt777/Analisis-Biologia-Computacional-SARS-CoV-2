# Análisis de Biología Computacional: SARS-CoV-2

## Descripción
Proyecto de análisis bioinformático de cinco variantes de SARS-CoV-2: Beta, Delta, Lambda, Ómicron y Gamma, utilizando el lenguaje de programación R.

## Objetivo
Analizar y comparar las secuencias genéticas mediante el cálculo de longitud, composición de bases nitrogenadas, porcentaje GC y generación de secuencias complementarias inversas.

## Variantes analizadas
- Beta
- Delta
- Lambda
- Ómicron
- Gamma

## Tecnologías utilizadas
- R
- RStudio
- ggplot2
- Archivos FASTA
- NCBI

## Metodología
1. Lectura de las secuencias FASTA.
2. Identificación y filtrado de bases nitrogenadas.
3. Cálculo de la longitud de cada secuencia.
4. Conteo de adenina (A), timina (T), citosina (C) y guanina (G).
5. Cálculo del porcentaje GC.
6. Generación de secuencias complementarias inversas.
7. Elaboración de tablas y gráficas comparativas.

## Resultados
El análisis genera dos gráficas:
- `composicion_bases.png`: comparación de la cantidad de cada base nitrogenada.
- `porcentaje_gc.png`: comparación del porcentaje GC entre variantes.

Los resultados muestran porcentajes GC cercanos al 38 % en las cinco variantes.

## Estructura del proyecto
```text
codigo/
secuencias/
resultados/
README.md
.gitignore
```

## Autora
Diana Laura De La Torre Trueba