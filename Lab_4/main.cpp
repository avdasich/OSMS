#include <iostream>
#include <cmath>
using namespace std;
const int M = 5;
const int N = (1 << M) - 1;

void gold(int xn, int yn, int seq[]) {
    int x[M], y[M];
    for (int i = 0; i < M; i++) {
        x[i] = (xn >> (M - 1 - i)) & 1;
        y[i] = (yn >> (M - 1 - i)) & 1;
    }
    for (int t = 0; t < N; t++) {
        seq[t] = x[4] ^ y[4];
        int fx = x[3] ^ x[4], fy = y[1] ^ y[4];
        for (int i = M - 1; i > 0; i--) {
            x[i] = x[i - 1];
            y[i] = y[i - 1];
        }
        x[0] = fx;
        y[0] = fy;
    }
}

double corr(int a[], int b[], int k) {
    int same = 0;
    for (int i = 0; i < N; i++)
        if (a[i] == b[(i + k) % N]) same++;
    return (2.0 * same - N) / N;
}

void printSeq(int a[], int k = 0) {
    for (int i = 0; i < N; i++) cout << a[(i + k) % N];
}

void properties(int a[]) {
    int ones = 0, runs[N + 1] = {}, start = 0, len = 1;
    for (int i = 0; i < N; i++) ones += a[i];
    cout << "Единиц: " << ones << ", нулей: " << N - ones << '\n';
    while (start < N && a[start] == a[(start + N - 1) % N]) start++;
    if (start == N) runs[N] = 1;
    else for (int i = 1; i <= N; i++) {
        if (a[(start + i) % N] == a[(start + i - 1) % N]) len++;
        else { runs[len]++; len = 1; }
    }
    for (int i = 1; i <= N; i++)
        if (runs[i]) cout << "Длина серии: " << i << ", количество: " << runs[i] << '\n';
}

int main() {
    int a[N], b[N];
    gold(2, 9, a);
    gold(3, 4, b);
    cout << "Последовательность 1: "; printSeq(a); cout << '\n';
    properties(a);
    cout << "Последовательность 2: "; printSeq(b); cout << '\n';
    properties(b);
    cout << "Сдвиг | Последовательность 1 | АКФ | Последовательность 2 | ВКФ\n";
    for (int k = 0; k <= N; k++) {
        cout << k << " | "; printSeq(a, k); cout << " | ";
        cout << corr(a, a, k) << " | "; printSeq(b, k); cout << " | " << corr(a, b, k) << '\n';
    }
}
