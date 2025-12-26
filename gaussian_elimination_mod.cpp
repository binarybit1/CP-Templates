#pragma once
#include <bits/stdc++.h>
using namespace std;
using ll = long long;

const ll MOD = 1e9 + 7;

struct LinearSystemMod {
    int numEquations;      // number of rows
    int numVariables;      // number of unknowns
    ll mod;                // modulus (typically prime)
    vector<vector<ll>> a;  // augmented matrix: numEquations x (numVariables + 1)
    vector<int> pivotRowForColumn; // pivotRowForColumn[col] = row index, or -1 if no pivot

    // Constructor
    LinearSystemMod(int n, int m, ll mod_ = 1e9 + 7LL)
        : numEquations(n),
          numVariables(m),
          mod(mod_),
          a(n, vector<ll>(m + 1, 0)),
          pivotRowForColumn(m, -1) {}

    // Set coefficient A[row][col]
    void setCoefficient(int row, int col, ll value) {
        value %= mod;
        if (value < 0) value += mod;
        a[row][col] = value;
    }

    // Set right-hand side b[row]
    void setRHS(int row, ll value) {
        value %= mod;
        if (value < 0) value += mod;
        a[row][numVariables] = value;
    }

    // Fast exponentiation: base^exp mod mod
    ll modPow(ll base, ll exp) const {
        base %= mod;
        if (base < 0) base += mod;
        ll result = 1 % mod;
        while (exp > 0) {
            if (exp & 1) result = (result * base) % mod;
            base = (base * base) % mod;
            exp >>= 1;
        }
        return result;
    }

    // Modular inverse (assumes mod is prime and base != 0)
    ll modInverse(ll base) const {
        return modPow(base, mod - 2);  // Fermat's little theorem
    }

    /*
     * Runs Gaussian elimination on the augmented matrix.
     *
     * Parameters:
     *   solution (out) - on success, filled with one solution (size = numVariables),
     *                    with all free variables set to 0.
     *
     * Returns:
     *   { isConsistent, pivotRowForColumn }
     *     - isConsistent == false : no solution (solution is undefined)
     *     - isConsistent == true  : at least one solution exists
     *         * pivotRowForColumn[col] != -1  -> variable col has a pivot (dependent)
     *         * pivotRowForColumn[col] == -1  -> variable col is free (infinite solutions)
     */
    pair<bool, vector<int>> solve(vector<ll>& solution) {
        // reset pivot info (in case solve is called multiple times)
        fill(pivotRowForColumn.begin(), pivotRowForColumn.end(), -1);

        int currentRow = 0;

        // 1. Gaussian elimination (to reduced row-echelon form over mod)
        for (int col = 0; col < numVariables && currentRow < numEquations; ++col) {
            // Find a pivot row for this column
            int selectedRow = -1;
            for (int row = currentRow; row < numEquations; ++row) {
                if (a[row][col] != 0) {
                    selectedRow = row;
                    break;
                }
            }
            if (selectedRow == -1) {
                // No pivot in this column -> this variable might be free
                continue;
            }

            // Move the pivot row to the current position
            swap(a[currentRow], a[selectedRow]);
            pivotRowForColumn[col] = currentRow;

            // Normalize pivot row so that pivot becomes 1
            ll pivotValue = a[currentRow][col];
            ll invPivot   = modInverse(pivotValue);
            for (int j = col; j <= numVariables; ++j) {  // include RHS
                a[currentRow][j] = a[currentRow][j] * invPivot % mod;
            }

            // Eliminate this column from all other rows
            for (int row = 0; row < numEquations; ++row) {
                if (row == currentRow) continue;
                if (a[row][col] == 0) continue;
                ll factor = a[row][col];
                for (int j = col; j <= numVariables; ++j) {
                    a[row][j] = (a[row][j] - factor * a[currentRow][j]) % mod;
                    if (a[row][j] < 0) a[row][j] += mod;
                }
            }

            ++currentRow;
        }

        // 2. Check for inconsistency: row like [0 0 ... 0 | nonZero]
        for (int row = 0; row < numEquations; ++row) {
            bool allZero = true;
            for (int col = 0; col < numVariables; ++col) {
                if (a[row][col] != 0) {
                    allZero = false;
                    break;
                }
            }
            if (allZero && a[row][numVariables] != 0) {
                // 0 = non-zero -> no solution
                return {false, pivotRowForColumn};
            }
        }

        // 3. Build one solution: free variables = 0
        solution.assign(numVariables, 0);
        for (int col = 0; col < numVariables; ++col) {
            int row = pivotRowForColumn[col];
            if (row != -1) {
                ll value = a[row][numVariables] % mod;
                if (value < 0) value += mod;
                solution[col] = value;
            }
        }

        // isConsistent = true
        return {true, pivotRowForColumn};
    }
};

// int main(){
//     int n, m;
//     std::cin >> n >> m;

//     LinearSystemMod lsm(n, m, MOD);

//     for(int i = 0; i < n; i++){
//         for(int j = 0; j < m; j++){
//             ll coeff;
//             std::cin >> coeff;
//             lsm.setCoefficient(i, j, coeff);
//         }
//         ll rhs;
//         std::cin >> rhs;
//         lsm.setRHS(i, rhs);
//     }

//     vector<ll> solution;
//     auto [isConsistent, pivotInfo] = lsm.solve(solution);

//     if(!isConsistent){
//         std::cout << -1 << "\n";
//     } else {
//         for(int i = 0; i < m; i++){
//             std::cout << solution[i] << " ";
//         }
//         std::cout << "\n";
//     }

//     return 0;
// }