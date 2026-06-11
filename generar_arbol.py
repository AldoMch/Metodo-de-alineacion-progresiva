import subprocess
import io
import sys

# Se intenta importar las bibliotecas requeridas, mostrando un mensaje de error claro si no existen
try:
    from Bio import Phylo
    import matplotlib.pyplot as plt
except ImportError:
    print("Error: Se requieren las bibliotecas 'biopython' y 'matplotlib'.")
    print("Por favor, instálalas usando el siguiente comando:")
    print("pip install biopython matplotlib")
    sys.exit(1)

def ejecutar_cpp_y_obtener_newick(ruta_binario: str = "./main") -> str:
    """
    Ejecuta el binario compilado en C++ y extrae la cadena en formato Newick de la salida estándar.
    Retorna la cadena Newick o lanza una excepción en caso de error.
    """
    try:
        resultado = subprocess.run([ruta_binario], capture_output=True, text=True, check=True)
    except FileNotFoundError:
        print(f"Error: No se encontró el ejecutable '{ruta_binario}'.")
        print("Asegúrate de compilar el código C++ antes de ejecutar este script.")
        print("Ejemplo: g++ main.cpp -o main")
        sys.exit(1)
    except subprocess.CalledProcessError as e:
        print(f"Error al ejecutar el código C++: {e}")
        print("Salida de error original:\n", e.stderr)
        sys.exit(1)
        
    salida = resultado.stdout
    lineas = salida.split('\n')
    
    # Buscar el resultado en formato Newick dentro de la salida de consola
    for i, linea in enumerate(lineas):
        if "Árbol Guía Resultante (Formato Newick):" in linea:
            if i + 1 < len(lineas):
                return lineas[i+1].strip()
                
    # Si llegamos aquí, no se encontró la cadena Newick
    print("Error: No se pudo extraer el árbol en formato Newick de la salida de C++.")
    sys.exit(1)

def dibujar_y_guardar_arbol(newick_str: str, archivo_salida: str = "arbol_guia.png") -> None:
    """
    Toma un string en formato Newick y utiliza matplotlib y biopython para generar una imagen.
    """
    try:
        # Biopython Phylo.read necesita un objeto de archivo o un stream
        arbol = Phylo.read(io.StringIO(newick_str), "newick")
        
        # Definir una paleta de colores modernos (formato hexadecimal)
        paleta_colores = [
            "#E63946", "#2A9D8F", "#8338EC", "#F4A261", "#3A86FF", 
            "#FF006E", "#06D6A0", "#E76F51", "#118AB2", "#FFBE0B"
        ]
        
        # Recorrer todos los clústeres y hojas (clades) y asignarles un color
        for i, clade in enumerate(arbol.find_clades()):
            clade.color = paleta_colores[i % len(paleta_colores)]
            
        # Configuración de la figura
        fig = plt.figure(figsize=(10, 8))
        axes = fig.add_subplot(1, 1, 1)
        # Dibujar el árbol (OJO: Biopython sobrescribe las etiquetas de los ejes por defecto al dibujar)
        Phylo.draw(arbol, axes=axes, do_show=False)
        
        # Debemos configurar nuestros títulos y etiquetas DESPUÉS de dibujar el árbol
        axes.set_title("Árbol Filogenético Guía", fontsize=16, fontweight='bold', pad=20)
        axes.set_xlabel("Distancia de Rama (Derivada de Needleman-Wunsch)", fontsize=12)
        axes.set_ylabel("Clústeres / Taxones", fontsize=12)
        
        # Ocultar los ejes de arriba y derecha para un diseño más limpio
        axes.spines['top'].set_visible(False)
        axes.spines['right'].set_visible(False)
        
        # Guardar la imagen en formato PNG con alta resolución
        fig.savefig(archivo_salida, dpi=300, bbox_inches="tight")
        print(f"Éxito: La imagen del árbol se ha generado y guardado en '{archivo_salida}'.")
        
    except Exception as e:
        print(f"Error al generar la imagen del árbol: {e}")
        sys.exit(1)

def main() -> None:
    """
    Función principal que orquesta la ejecución del pipeline.
    """
    print("Iniciando procesamiento...\n1. Ejecutando alineamiento en C++...")
    newick_str = ejecutar_cpp_y_obtener_newick()
    
    print(f"   -> Cadena Newick extraída con éxito: {newick_str}\n")
    
    print("2. Generando visualización del árbol...")
    dibujar_y_guardar_arbol(newick_str, "arbol_guia.png")
    
if __name__ == "__main__":
    main()
