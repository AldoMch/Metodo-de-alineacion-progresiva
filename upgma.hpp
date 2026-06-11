#ifndef UPGMA_HPP
#define UPGMA_HPP

#include <vector>
#include <string>
#include <iostream>
#include <limits>
#include <iomanip>
#include "needleman_wunsch.hpp"

using namespace std;

struct NodoUpgma {
    string nombre;
    int id;
    int tamano; // Número de secuencias originales en este clúster
    int id_hijo_izquierdo;
    int id_hijo_derecho;
    double altura; // Distancia a la que fueron fusionados
    vector<pair<string, string>> perfil; // Perfil alineado de las secuencias en este clúster

    NodoUpgma(string nom, int i, int tam, vector<pair<string, string>> p = {}) 
        : nombre(nom), id(i), tamano(tam), id_hijo_izquierdo(-1), id_hijo_derecho(-1), altura(0.0), perfil(p) {}
};

void imprimirMatriz(const vector<vector<double>>& matriz, const vector<int>& clusters_activos, const vector<NodoUpgma>& nodos) {
    cout << fixed << setprecision(2);
    cout << "\nMatriz de Distancias:\n";
    cout << "    ";
    for (int i : clusters_activos) {
        cout << setw(8) << nodos[i].nombre;
    }
    cout << "\n";
    for (int i : clusters_activos) {
        cout << setw(4) << nodos[i].nombre;
        for (int j : clusters_activos) {
            if (i == j) cout << setw(8) << "0.00";
            else if (matriz[i][j] == numeric_limits<double>::max()) cout << setw(8) << "INF";
            else cout << setw(8) << matriz[i][j];
        }
        cout << "\n";
    }
}

// Función para generar el formato Newick recursivamente
string generarNewick(int id_nodo, const vector<NodoUpgma>& nodos) {
    const NodoUpgma& nodo = nodos[id_nodo];
    if (nodo.id_hijo_izquierdo == -1 && nodo.id_hijo_derecho == -1) {
        return nodo.nombre;
    }
    
    string cadena_izquierda = generarNewick(nodo.id_hijo_izquierdo, nodos);
    string cadena_derecha = generarNewick(nodo.id_hijo_derecho, nodos);
    
    // En UPGMA, la longitud de la rama es la altura del padre menos la altura del hijo
    double dist_izquierda = nodo.altura - nodos[nodo.id_hijo_izquierdo].altura;
    double dist_derecha = nodo.altura - nodos[nodo.id_hijo_derecho].altura;
    
    return "(" + cadena_izquierda + ":" + to_string(dist_izquierda) + "," + 
           cadena_derecha + ":" + to_string(dist_derecha) + ")";
}

// Función para imprimir el árbol lateralmente en consola
void imprimirArbolLateral(int id_nodo, const vector<NodoUpgma>& nodos, const string& prefijo = "", bool es_ultimo = true, bool es_raiz = true) {
    const NodoUpgma& nodo = nodos[id_nodo];
    
    if (nodo.id_hijo_derecho != -1) {
        imprimirArbolLateral(nodo.id_hijo_derecho, nodos, prefijo + (es_raiz ? "" : (es_ultimo ? "│   " : "    ")), false, false);
    }
    
    cout << prefijo << (es_raiz ? "" : (es_ultimo ? "└── " : "┌── ")) << nodo.nombre;
    if (nodo.id_hijo_izquierdo == -1 && nodo.id_hijo_derecho == -1) {
        // Nodo hoja
    } else {
        cout << " (h=" << fixed << setprecision(2) << nodo.altura << ")";
    }
    cout << "\n";
    
    if (nodo.id_hijo_izquierdo != -1) {
        imprimirArbolLateral(nodo.id_hijo_izquierdo, nodos, prefijo + (es_raiz ? "" : (es_ultimo ? "    " : "│   ")), true, false);
    }
}

pair<string, vector<pair<string, string>>> construirArbolGuia(const vector<string>& nombres_secuencias, const vector<string>& secuencias, const vector<vector<double>>& matriz_inicial) {
    int n = nombres_secuencias.size();
    if (n == 0) return {"", {}};
    if (n == 1) return {nombres_secuencias[0], {{nombres_secuencias[0], secuencias[0]}}};

    vector<NodoUpgma> nodos;
    vector<int> clusters_activos;
    
    // Nodos máximos = 2*N - 1
    int max_nodos = 2 * n - 1;
    vector<vector<double>> matriz(max_nodos, vector<double>(max_nodos, numeric_limits<double>::max()));

    for (int i = 0; i < n; ++i) {
        nodos.push_back(NodoUpgma(nombres_secuencias[i], i, 1, {{nombres_secuencias[i], secuencias[i]}}));
        clusters_activos.push_back(i);
        for (int j = 0; j < n; ++j) {
            matriz[i][j] = matriz_inicial[i][j];
        }
    }

    int id_actual = n;

    while (clusters_activos.size() > 1) {
        imprimirMatriz(matriz, clusters_activos, nodos);

        // Encontrar distancia mínima
        double dist_minima = numeric_limits<double>::max();
        int min_i = -1, min_j = -1;
        int idx_i = -1, idx_j = -1;

        for (size_t i = 0; i < clusters_activos.size(); ++i) {
            for (size_t j = i + 1; j < clusters_activos.size(); ++j) {
                int c1 = clusters_activos[i];
                int c2 = clusters_activos[j];
                if (matriz[c1][c2] < dist_minima) {
                    dist_minima = matriz[c1][c2];
                    min_i = c1;
                    min_j = c2;
                    idx_i = i;
                    idx_j = j;
                }
            }
        }   

        cout << "Fusionando " << nodos[min_i].nombre << " y " << nodos[min_j].nombre 
                  << " con distancia " << dist_minima << "\n";

        // Crear nuevo nodo
        string nuevo_nombre = "C" + to_string(id_actual - n + 1);
        int nuevo_tamano = nodos[min_i].tamano + nodos[min_j].tamano;
        
        vector<pair<string, string>> nuevo_perfil = alinearPerfiles(nodos[min_i].perfil, nodos[min_j].perfil);
        
        NodoUpgma nuevo_nodo(nuevo_nombre, id_actual, nuevo_tamano, nuevo_perfil);
        nuevo_nodo.id_hijo_izquierdo = min_i;
        nuevo_nodo.id_hijo_derecho = min_j;
        nuevo_nodo.altura = dist_minima / 2.0;
        
        nodos.push_back(nuevo_nodo);

        // Actualizar matriz con las nuevas distancias del clúster
        for (int c : clusters_activos) {
            if (c != min_i && c != min_j) {
                double d1 = matriz[min_i][c];
                double d2 = matriz[min_j][c];
                double nueva_d = (d1 * nodos[min_i].tamano + d2 * nodos[min_j].tamano) / (double)nuevo_tamano;
                matriz[id_actual][c] = nueva_d;
                matriz[c][id_actual] = nueva_d;
            }
        }

        // Eliminar clústeres antiguos y agregar el nuevo
        if (idx_i > idx_j) {
            clusters_activos.erase(clusters_activos.begin() + idx_i);
            clusters_activos.erase(clusters_activos.begin() + idx_j);
        } else {
            clusters_activos.erase(clusters_activos.begin() + idx_j);
            clusters_activos.erase(clusters_activos.begin() + idx_i);
        }
        clusters_activos.push_back(id_actual);

        id_actual++;
    }

    cout << "\nÁrbol Guía Visual:\n";
    imprimirArbolLateral(nodos.back().id, nodos);
    
    cout << "\nAltura final del clúster raíz: " << nodos.back().altura << "\n";
    string newick = generarNewick(nodos.back().id, nodos) + ";";
    return {newick, nodos.back().perfil};
}

#endif
