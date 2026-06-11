#ifndef FASTA_READER_HPP
#define FASTA_READER_HPP

#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <filesystem>

using namespace std;

// Estructura para almacenar la secuencia leída
struct SecuenciaFasta {
    string nombre;
    string secuencia;
};

class LectorFasta {
public:
    // Lee todos los archivos .fasta de un directorio dado
    static vector<SecuenciaFasta> leerDirectorio(const string& ruta_directorio) {
        vector<SecuenciaFasta> secuencias_cargadas;
        
        try {
            for (const auto& entry : std::filesystem::directory_iterator(ruta_directorio)) {
                if (entry.path().extension() == ".fasta") {
                    leerArchivo(entry.path().string(), secuencias_cargadas);
                }
            }
            
            // Renombrar dinámicamente a S1, S2, S3... y mostrar el mapeo
            cout << "\n--- Mapeo de Secuencias Cargadas ---" << endl;
            for (size_t i = 0; i < secuencias_cargadas.size(); ++i) {
                string nuevo_nombre = "S" + to_string(i + 1);
                cout << secuencias_cargadas[i].nombre << " = " << nuevo_nombre << endl;
                secuencias_cargadas[i].nombre = nuevo_nombre;
            }
            cout << "------------------------------------\n" << endl;
            
        } catch (const std::filesystem::filesystem_error& e) {
            cerr << "Error al acceder al directorio: " << e.what() << '\n';
        }

        return secuencias_cargadas;
    }

private:
    // Lee un archivo FASTA individual
    static void leerArchivo(const string& ruta_archivo, vector<SecuenciaFasta>& secuencias_cargadas) {
        ifstream archivo(ruta_archivo);
        if (!archivo.is_open()) {
            cerr << "No se pudo abrir el archivo: " << ruta_archivo << endl;
            return;
        }

        string linea;
        string nombre_actual = "";
        string secuencia_actual = "";
        
        // Extraemos el nombre del archivo sin extensión para usarlo como nombre de la secuencia (ej. "Escherichia_coli")
        std::filesystem::path path_obj(ruta_archivo);
        string nombre_archivo = path_obj.stem().string();

        while (getline(archivo, linea)) {
            // Ignorar líneas vacías
            if (linea.empty() || linea == "\r") continue;
            
            // Eliminar salto de línea tipo Windows si existe (\r)
            if (linea.back() == '\r') {
                linea.pop_back();
            }

            if (linea[0] == '>') {
                // Si ya había una secuencia leyéndose, la guardamos
                if (!secuencia_actual.empty()) {
                    secuencias_cargadas.push_back({nombre_actual, secuencia_actual});
                    secuencia_actual = "";
                }
                // Si un archivo tiene múltiples secuencias, al nombre le agregamos un sufijo (aunque por lo general tienen 1)
                nombre_actual = nombre_archivo; 
            } else {
                secuencia_actual += linea;
            }
        }

        // Guardar la última secuencia del archivo
        if (!nombre_actual.empty() && !secuencia_actual.empty()) {
            secuencias_cargadas.push_back({nombre_actual, secuencia_actual});
        }

        archivo.close();
    }
};

#endif
