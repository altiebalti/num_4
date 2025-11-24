// Зроблено Тарасенком Олександром
// Група: ТК-31
// Варіант 8

#include <vector>
#include <iostream>
#include <cmath>
#include <iomanip>

using namespace std;

const double A = -4;
const double B = -3;
const int N = 10; 
const double EPSILON = 1e-6; 

double f(double x) {
    return pow(x, 4) + pow(x, 3) - 6 * pow(x, 2) + 20 * x - 16 * cos(x);
}

double lagrange_basis(double x, int k, const vector<double>& nodes) {
    double lk = 1.0;
    int n = nodes.size();
    for (int i = 0; i < n; ++i) {
        if (i != k) {
            lk *= (x - nodes[i]) / (nodes[k] - nodes[i]);
        }
    }
    return lk;
}

double lagrange_poly(double x, const vector<double>& nodes, const vector<double>& values) {
    double L = 0.0;
    int n = nodes.size();
    for (int k = 0; k < n; ++k) {
        L += values[k] * lagrange_basis(x, k, nodes);
    }
    return L;
}

void generate_equally_spaced_nodes(vector<double>& nodes) {
    double h = (B - A) / (N - 1);
    for (int i = 0; i < N; ++i) {
        nodes[i] = A + i * h;
    }
}

void generate_chebyshev_nodes(vector<double>& nodes) {
    for (int i = 0; i < N; ++i) {
        double tau = cos(M_PI * (2.0 * i + 1.0) / (2.0 * N));
        nodes[i] = 0.5 * (B - A) * tau + 0.5 * (A + B);
    }
}

void print_nodes_table(const vector<double>& nodes, const vector<double>& values) {
    cout << "\n   [Table of Nodes and Values]\n";
    cout << "   i |      x_i      |      f(x_i)     " << endl;
    cout << "-----+---------------+-----------------" << endl;
    for (size_t i = 0; i < nodes.size(); ++i) {
        cout << setw(4) << i << " | " 
             << setw(13) << nodes[i] << " | " 
             << setw(13) << values[i] << endl;
    }
    cout << endl;
}

double bisection_lagrange(const vector<double>& nodes, const vector<double>& values) {
    double a = A;
    double b = B;
    
    cout << "   [Bisection Method Log]\n";
    
    if (lagrange_poly(a, nodes, values) * lagrange_poly(b, nodes, values) > 0) {
        cout << "   (!) Signs at interval ends match. Searching for sub-interval...\n";
        int idx1 = -1, idx2 = -1;
        for (int i = 0; i < N - 1; ++i) {
            if (values[i] * values[i+1] < 0) {
                idx1 = i;
                idx2 = i + 1;
                cout << "   -> Found sign change between nodes " << idx1 << " and " << idx2 << endl;
                break;
            }
        }
        
        if (idx1 != -1) {
            a = nodes[idx1];
            b = nodes[idx2];
            cout << "   -> New interval: [" << a << ", " << b << "]\n";
        } else {
            cout << "   -> Warning: No sign change found between nodes.\n";
        }
    }
    
    cout << "   Iter |       a       |       b       |      mid      |    L(mid)   " << endl;
    cout << "--------+---------------+---------------+---------------+-------------" << endl;

    double root = 0.0;
    int iter = 0;
    while ((b - a) >= EPSILON) {
        iter++;
        root = (a + b) / 2.0;
        double L_val = lagrange_poly(root, nodes, values);

        cout << setw(7) << iter << " | " 
             << setw(13) << a << " | " 
             << setw(13) << b << " | " 
             << setw(13) << root << " | " 
             << setw(13) << L_val << endl;

        if (L_val == 0.0) {
            return root; 
        } else if (lagrange_poly(a, nodes, values) * L_val < 0) {
            b = root;
        } else {
            a = root;
        }
    }
    return root;
}

int main() {
    cout << fixed << setprecision(8);
    cout << "Solution of the nonlinear equation using the Lagrange interpolation polynomial\n";
    cout << "Interval of root localization: [" << A << ", " << B << "]\n";
    cout << "Number of nodes: " << N << "\n\n";

    vector<double> nodes(N);
    vector<double> values(N);
    double root;


    cout << "## 1) 10 Equally spaced nodes\n";
    generate_equally_spaced_nodes(nodes);

    for (int i = 0; i < N; ++i) {
        values[i] = f(nodes[i]);
    }
    
    print_nodes_table(nodes, values);
    root = bisection_lagrange(nodes, values);
    
    cout << "---------------------------------------------" << endl;
    cout << "  RESULT:" << endl;
    cout << "  - Found root L(x)=0: " << root << endl;
    cout << "  - Accuracy f(root): " << f(root) << "\n\n\n";


    cout << "## 2) 10 Chebyshev nodes\n";
    generate_chebyshev_nodes(nodes);

    for (int i = 0; i < N; ++i) {
        values[i] = f(nodes[i]);
    }

    print_nodes_table(nodes, values);
    root = bisection_lagrange(nodes, values);
    
    cout << "---------------------------------------------" << endl;
    cout << "  RESULT:" << endl;
    cout << "  - Found root L(x)=0: " << root << endl;
    cout << "  - Accuracy f(root): " << f(root) << "\n\n";

    return 0;
}