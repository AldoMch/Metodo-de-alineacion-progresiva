#ifndef NEEDLEMAN_WUNSCH_HPP
#define NEEDLEMAN_WUNSCH_HPP

#include <string>
#include <vector>
#include <algorithm>
#include <iostream>

using namespace std;

int calcularDistanciaNW(const string& sec1, const string& sec2) {
    int m = sec1.length();
    int n = sec2.length();
    
    vector<vector<int>> dp(m + 1, vector<int>(n + 1, 0));
    
    // Penalizaciones
    int match = 0;
    int mismatch = 1;
    int gap = 1;
    
    // Inicializar primera columna y primera fila
    for (int i = 0; i <= m; ++i) dp[i][0] = i * gap;
    for (int j = 0; j <= n; ++j) dp[0][j] = j * gap;
    
    for (int i = 1; i <= m; ++i) {
        for (int j = 1; j <= n; ++j) {
            int costo;
            if (sec1[i - 1] == 'X' || sec2[j - 1] == 'X') {
                costo = 0; // s(X, a) = s(X, b) = 0
            } else if (sec1[i - 1] == sec2[j - 1]) {
                costo = match; // s(a, a) = 0
            } else {
                costo = mismatch; // s(a, b) = 1
            }
            dp[i][j] = min({
                dp[i - 1][j - 1] + costo,      // match / mismatch
                dp[i - 1][j] + gap,      // deleción (gap en sec2)
                dp[i][j - 1] + gap       // inserción (gap en sec1)
            });
        }
    }
    
    return dp[m][n];
}


// Función de costo de sustitución entre dos caracteres
double costoSustitucion(char c1, char c2) {
    if (c1 == 'X' || c2 == 'X') return 0.0;
    if (c1 == c2) return 0.0;
    return 1.0;
}

// Función de costo de gap contra un carácter
double costoGap(char c) {
    if (c == 'X') return 0.0;
    return 1.0;
}

vector<pair<string, string>> alinearPerfiles(const vector<pair<string, string>>& p1, const vector<pair<string, string>>& p2) {
    int m = p1[0].second.length();
    int n = p2[0].second.length();
    
    vector<vector<double>> dp(m + 1, vector<double>(n + 1, 0.0));
    vector<vector<int>> dir(m + 1, vector<int>(n + 1, 0));
    
    // Inicializar primera columna (gap en P2)
    for (int i = 1; i <= m; ++i) {
        double costo = 0.0;
        for (const auto& s1 : p1) {
            for (size_t l = 0; l < p2.size(); ++l) {
                costo += costoGap(s1.second[i - 1]);
            }
        }
        dp[i][0] = dp[i - 1][0] + costo;
        dir[i][0] = 1;
    }
    
    // Inicializar primera fila (gap en P1)
    for (int j = 1; j <= n; ++j) {
        double costo = 0.0;
        for (size_t l = 0; l < p1.size(); ++l) {
            for (const auto& s2 : p2) {
                costo += costoGap(s2.second[j - 1]);
            }
        }
        dp[0][j] = dp[0][j - 1] + costo;
        dir[0][j] = 2;
    }
    
    for (int i = 1; i <= m; ++i) {
        for (int j = 1; j <= n; ++j) {
            // Costo diagonal: suma SP de pares cruzados
            double costo_sub = 0.0;
            for (const auto& s1 : p1) {
                for (const auto& s2 : p2) {
                    costo_sub += costoSustitucion(s1.second[i - 1], s2.second[j - 1]);
                }
            }
            
            // Costo gap arriba (gap en P2): suma SP
            double gap_up = 0.0;
            for (const auto& s1 : p1) {
                for (size_t l = 0; l < p2.size(); ++l) {
                    gap_up += costoGap(s1.second[i - 1]);
                }
            }
            
            // Costo gap izquierda (gap en P1): suma SP
            double gap_left = 0.0;
            for (size_t l = 0; l < p1.size(); ++l) {
                for (const auto& s2 : p2) {
                    gap_left += costoGap(s2.second[j - 1]);
                }
            }
            
            double score_diag = dp[i - 1][j - 1] + costo_sub;
            double score_up = dp[i - 1][j] + gap_up;
            double score_left = dp[i][j - 1] + gap_left;
            
            if (score_diag <= score_up && score_diag <= score_left) {
                dp[i][j] = score_diag;
                dir[i][j] = 0;
            } else if (score_up <= score_left) {
                dp[i][j] = score_up;
                dir[i][j] = 1;
            } else {
                dp[i][j] = score_left;
                dir[i][j] = 2;
            }
        }
    }
    
    // Backtracking
    int i = m, j = n;
    vector<string> alinea1(p1.size(), "");
    vector<string> alinea2(p2.size(), "");
    
    while (i > 0 || j > 0) {
        if (i > 0 && j > 0 && dir[i][j] == 0) {
            for (size_t k = 0; k < p1.size(); ++k) alinea1[k] += p1[k].second[i - 1];
            for (size_t k = 0; k < p2.size(); ++k) alinea2[k] += p2[k].second[j - 1];
            i--; j--;
        } else if (i > 0 && dir[i][j] == 1) {
            for (size_t k = 0; k < p1.size(); ++k) alinea1[k] += p1[k].second[i - 1];
            for (size_t k = 0; k < p2.size(); ++k) alinea2[k] += 'X';
            i--;
        } else {
            for (size_t k = 0; k < p1.size(); ++k) alinea1[k] += 'X';
            for (size_t k = 0; k < p2.size(); ++k) alinea2[k] += p2[k].second[j - 1];
            j--;
        }
    }
    
    vector<pair<string, string>> p_final;
    for (size_t k = 0; k < alinea1.size(); ++k) {
        reverse(alinea1[k].begin(), alinea1[k].end());
        p_final.push_back({p1[k].first, alinea1[k]});
    }
    for (size_t k = 0; k < alinea2.size(); ++k) {
        reverse(alinea2[k].begin(), alinea2[k].end());
        p_final.push_back({p2[k].first, alinea2[k]});
    }
    
    return p_final;
}

#endif
