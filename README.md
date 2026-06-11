# Alineamiento Múltiple de Secuencias y Árbol UPGMA

Este proyecto implementa un pipeline bioinformático para el alineamiento múltiple de secuencias. Utiliza código nativo en C++ para realizar cálculos de distancias mediante Needleman-Wunsch, construye un árbol guía filogenético utilizando UPGMA y genera una visualización gráfica automatizada mediante Python.

## 🚀 Requisitos Previos

- Compilador de C++ (ej. `g++`)
- Python 3.x

## 🛠 Configuración e Instalación

Es altamente recomendable utilizar un entorno virtual para las dependencias de Python. Sigue estos pasos:

1. **Crear y activar el entorno virtual:**
   ```bash
   python3 -m venv .venv
   source .venv/bin/activate  # En Windows usa: .venv\Scripts\activate
   ```

2. **Instalar dependencias de Python:**
   ```bash
   pip install biopython matplotlib
   ```

## 💻 Uso

1. **Compilar el programa en C++:**
   ```bash
   g++ main.cpp -o main
   ```

2. **Generar alineamiento y visualizar el árbol:**
   El siguiente comando ejecutará el código C++ automáticamente, interceptará el formato Newick y generará el archivo `arbol_guia.png`.
   ```bash
   python generar_arbol.py
   ```

## ⚙️ Configuración (Archivos vs Código)

En el archivo `main.cpp`, encontrarás la variable bandera `usar_archivos_fasta`:
- **`true`:** El programa cargará y procesará dinámicamente todos los archivos `.fasta` que se encuentren en la carpeta `./file`.
- **`false`:** El programa omitirá la carpeta y ejecutará el alineamiento utilizando las secuencias que hayas definido estáticamente en el propio código fuente (`main.cpp`).
