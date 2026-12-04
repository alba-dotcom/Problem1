# Problem1 NUESTRO CÓDIGO DEL V0!
#(creo que no tiene las correcciones)

---
# 1. Buscamos los archivos en el poryecto 
list.files("data/raw")

# 2. Cargamos los datos y modificamos sus nombres 

datos <- read.csv("data/raw/fpkm_table.csv")
genes <- read.csv("data/raw/rows-genes.csv")
muestras <- read.csv("data/raw/columns-samples.csv")
pacientes <- read.csv("data/raw/DonorInformation.csv")

# 3. Vemos los datos
dim(datos)
head(datos[, 1:5])   
names(genes)         
---

# 4. Convertimos los datos en una matriz numerica
# Quitamos la primera columna (identificadores de gen) y el resto se convierte en matriz.

datos_numericos <- datos[, -1]
matriz <- as.matrix(datos_numericos)

#ponemos nombres a las filas (simbolo del gen); si no, el heatmap
# mostraria solo numeros. make.unique evita problemas si un simbolo se repite.
# Si da error, cambiad "gene_symbol" por el nombre que salga en names(genes).
rownames(matriz) <- make.unique(as.character(genes$Gene.symbol))

# NUEVO: comprobacion de seguridad. Cada columna de la matriz debe ser una fila
# de los metadatos de muestras; si no coinciden, el script se para con un aviso.
stopifnot("Las columnas de la matriz no coinciden con columns-samples.csv" =
            ncol(matriz) == nrow(muestras))


# 5. Filtramos y anadimos logaritmos para cambiar la escala de los datos

# NUEVO: quitamos los genes poco expresados (media de FPKM <= 1). Con ~50000
# genes, muchos son casi ceros y no aportan informacion al heatmap.
matriz <- matriz[rowMeans(matriz) > 1, ]
dim(matriz)   # cuantos genes quedan

# Log2 para que unos pocos genes con valores muy altos no dominen la escala de color.
# Se suma 1 para no hacer log(0).
matriz_log <- log2(matriz + 1)
head(matriz_log[, 1:5])   # NUEVO: solo 5 columnas


# 6. Para ver como seria la estructura del heatmap, probamos con unos cuantos datos, no todos

# se eligen los 20 MAS VARIABLES
varianzas <- apply(matriz_log, 1, var)                      # varianza de cada gen (por filas)
genes_top <- order(varianzas, decreasing = TRUE)[1:20]

# Subconjunto: 20 genes mas variables x 30 primeras muestras
matriz_prueba <- matriz_log[genes_top, 1:30]

# Heatmap crudo (V0): sin ordenar ni agrupar filas/columnas (Rowv = NA, Colv = NA)
heatmap(matriz_prueba,
        Rowv = NA,
        Colv = NA,
        scale = "none")
#iwrghfwhkjwdhc