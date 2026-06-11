#include <iostream>
#include <vector>
#include <string>
#include <fstream>
#include <algorithm>
#include "needleman_wunsch.hpp"
#include "upgma.hpp"
#include "fasta_reader.hpp"

using namespace std;

int main() {
    bool usar_archivos_fasta = true; // Cambiar a 'false' para usar secuencias manuales en el código
    
    vector<string> nombres_secuencias;
    vector<string> secuencias;

    if (usar_archivos_fasta) {
        // Cargar secuencias dinámicamente desde los archivos .fasta en la carpeta "file"
        string ruta_fasta = "./file";
        vector<SecuenciaFasta> datos_fasta = LectorFasta::leerDirectorio(ruta_fasta);

        if (datos_fasta.empty()) {
            cerr << "No se encontraron secuencias en la carpeta " << ruta_fasta << endl;
            return 1;
        }

        for (const auto& dato : datos_fasta) {
            nombres_secuencias.push_back(dato.nombre);
            secuencias.push_back(dato.secuencia);
        }
    } else {
        // Ingresar secuencias manualmente mediante el código como se hacía anteriormente
        nombres_secuencias = {"Seq1", "Seq2", "Seq3"};
        secuencias = {
            "ATGCGT",
            "ATGCGA",
            "AGGCGT"
        };
    }

    int n = secuencias.size();
    
    cout << "    Distancias de Needleman-Wunsch    \n";
    vector<vector<double>> matriz_distancias(n, vector<double>(n, 0.0));
    
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            int dist = calcularDistanciaNW(secuencias[i], secuencias[j]);
            matriz_distancias[i][j] = dist;
            matriz_distancias[j][i] = dist; 
            cout << "Dist(" << nombres_secuencias[i] << ", " << nombres_secuencias[j] << ") = " << dist << "\n";
        }
    }

    cout << "\n--- Construcción del Árbol Guía UPGMA ---\n";
    auto resultado = construirArbolGuia(nombres_secuencias, secuencias, matriz_distancias);
    string arbol = resultado.first;
    vector<pair<string, string>> alineamiento_final = resultado.second;
    
    cout << "\nÁrbol Guía Resultante (Formato Newick):\n";
    cout << arbol << "\n";

    // Ordenar alfabéticamente por nombre
    sort(alineamiento_final.begin(), alineamiento_final.end(), [](const pair<string, string>& a, const pair<string, string>& b) {
        return a.first < b.first;
    });

    cout << "\n--- Alineamiento Múltiple Final (Con X) ---\n";
    for (const auto& par : alineamiento_final) {
        string seq_with_x = par.second;
        replace(seq_with_x.begin(), seq_with_x.end(), '-', 'X');
        cout << par.first << ": " << seq_with_x << "\n";
    }

    cout << "\n--- Alineamiento Múltiple Final (Sin X) ---\n";
    ofstream out("alineamiento_final.txt");
    for (const auto& par : alineamiento_final) {
        cout << par.first << ": " << par.second << "\n";
        if (out.is_open()) {
            out << par.first << ": " << par.second << "\n";
        }
    }
    if (out.is_open()) {
        out.close();
        cout << "\nAlineamiento guardado en 'alineamiento_final.txt'\n";
    } else {
        cerr << "\nError al guardar 'alineamiento_final.txt'\n";
    }

    return 0;
}
