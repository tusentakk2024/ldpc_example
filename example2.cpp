#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <ipp.h>

// Windowsのmax/minマクロがstd::maxと競合するのを防ぐ定義（必須）
#define NOMINMAX 
#include <windows.h>

// 符号（正なら1.0、負なら-1.0）を返すインライン関数
inline double sign_double(double x) {
    return (x >= 0.0) ? 1.0 : -1.0;
}

// 1. パリティ検査行列 H の自動生成クラス (QC-LDPC)
class QcLdpcGenerator {
public:
    static std::vector<std::vector<int>> build_matrix(int N, const std::vector<std::vector<int>>& base_matrix) {
        int base_rows = base_matrix.size();
        int base_cols = base_matrix[0].size(); // 修正: 2次元目の要素数を正確に取得
        int C = base_rows * N;
        int R = base_cols * N;

        std::vector<std::vector<int>> H(C, std::vector<int>(R, 0));
        std::vector<int> dst_cols(N);

        for (int bi = 0; bi < base_rows; ++bi) {
            for (int bj = 0; bj < base_cols; ++bj) {
                int shift_amount = base_matrix[bi][bj];
                if (shift_amount == -1) continue;

                int actual_shift = shift_amount % N;
                for (int i = 0; i < N; ++i) {
                    dst_cols[i] = (i + actual_shift) % N;
                }

                for (int i = 0; i < N; ++i) {
                    H[bi * N + i][bj * N + dst_cols[i]] = 1;
                }
            }
        }
        return H;
    }
};

// 2. 極限高速化版 Intel IPP Sum-Product 復号クラス
class LdpcDecoderIppUltra {
private:
    int M, N_bits;
    std::vector<std::vector<int>> bit_to_check;
    std::vector<std::vector<int>> check_to_bit;
    std::vector<std::vector<double>> q_v2c;
    std::vector<std::vector<double>> r_c2v;

public:
    LdpcDecoderIppUltra(int m, int n, const std::vector<std::vector<int>>& H) : M(m), N_bits(n) {
        bit_to_check.resize(N_bits);
        check_to_bit.resize(M);
        q_v2c.resize(N_bits, std::vector<double>(M, 0.0));
        r_c2v.resize(M, std::vector<double>(N_bits, 0.0));

        for (int i = 0; i < M; ++i) {
            for (int j = 0; j < N_bits; ++j) {
                if (H[i][j] == 1) {
                    check_to_bit[i].push_back(j);
                    bit_to_check[j].push_back(i);
                }
            }
        }
    }

    std::vector<int> decode(const std::vector<double>& L_channel, int max_iter) {
        for (int j = 0; j < N_bits; ++j) {
            for (int i : bit_to_check[j]) q_v2c[j][i] = L_channel[j];
        }

        std::vector<int> decoded_bits(N_bits, 0);

        // 修正点: マクロ展開を抑制するため (std::max) と記述
        size_t max_degree = 0;
        for (int i = 0; i < M; ++i) {
            max_degree = (std::max)(max_degree, check_to_bit[i].size());
        }

        std::vector<double> src_x(max_degree);
        std::vector<double> exp_x(max_degree);
        std::vector<double> num(max_degree);
        std::vector<double> den(max_degree);
        std::vector<double> div_res(max_degree);
        std::vector<double> phi_res(max_degree);
        std::vector<double> signs(max_degree);
        std::vector<double> sum_phi_minus_me(max_degree);

        for (int iter = 0; iter < max_iter; ++iter) {
            for (int i = 0; i < M; ++i) {
                int deg = check_to_bit[i].size();

                for (int d = 0; d < deg; ++d) {
                    double val = q_v2c[check_to_bit[i][d]][i];
                    signs[d] = sign_double(val);
                    double abs_val = std::abs(val);
                    src_x[d] = (abs_val < 1e-12) ? 1e-12 : abs_val;
                }

                ippsExp_64f(src_x.data(), exp_x.data(), deg);
                ippsAddC_64f(exp_x.data(), 1.0, num.data(), deg);
                ippsSubC_64f(exp_x.data(), 1.0, den.data(), deg);
                ippsDiv_64f(den.data(), num.data(), div_res.data(), deg);
                ippsLn_64f(div_res.data(), phi_res.data(), deg);

                double total_sum_phi = 0.0;
                ippsSum_64f(phi_res.data(), deg, &total_sum_phi);
                ippsSubCRev_64f(phi_res.data(), total_sum_phi, sum_phi_minus_me.data(), deg);

                for (int d = 0; d < deg; ++d) {
                    if (sum_phi_minus_me[d] < 1e-12) sum_phi_minus_me[d] = 1e-12;
                }

                double total_sign_prod = 1.0;
                for (int d = 0; d < deg; ++d) total_sign_prod *= signs[d];

                ippsExp_64f(sum_phi_minus_me.data(), exp_x.data(), deg);
                ippsAddC_64f(exp_x.data(), 1.0, num.data(), deg);
                ippsSubC_64f(exp_x.data(), 1.0, den.data(), deg);
                ippsDiv_64f(den.data(), num.data(), div_res.data(), deg);
                ippsLn_64f(div_res.data(), src_x.data(), deg);

                for (int d = 0; d < deg; ++d) {
                    int j = check_to_bit[i][d];
                    double final_sign = total_sign_prod * signs[d];
                    r_c2v[i][j] = final_sign * src_x[d];
                }
            }

            std::vector<double> L_total(N_bits, 0.0);
            for (int j = 0; j < N_bits; ++j) {
                L_total[j] = L_channel[j];
                for (int i : bit_to_check[j]) L_total[j] += r_c2v[i][j];
                decoded_bits[j] = (L_total[j] < 0.0) ? 1 : 0;
                for (int i : bit_to_check[j]) q_v2c[j][i] = L_total[j] - r_c2v[i][j];
            }

            bool success = true;
            for (int i = 0; i < M; ++i) {
                int syndrome = 0;
                for (int j : check_to_bit[i]) syndrome ^= decoded_bits[j];
                if (syndrome != 0) { success = false; break; }
            }

            if (success) {
                std::cout << "[Info] 反復 " << iter + 1 << " 回目で正常に収束・復号完了しました。\n";
                return decoded_bits;
            }
        }
        std::cout << "[Warning] 最大反復回数に達しましたが、未収束です。\n";
        return decoded_bits;
    }
};

// 3. メイン制御
int main() {
    SetConsoleOutputCP(65001);
    ippInit();

    int N_size = 3;
    std::vector<std::vector<int>> base_matrix = {
        { 0,  1, -1,  2},
        { 2, -1,  0,  1}
    };

    int C_rows = base_matrix.size() * N_size;
    int R_cols = base_matrix[0].size() * N_size;

    std::cout << ">> 1. 巨大パリティ検査行列 H 生成中...\n";
    std::vector<std::vector<int>> H = QcLdpcGenerator::build_matrix(N_size, base_matrix);

    std::vector<double> L_channel = { 2.5, 3.1, 2.8, 1.9, -1.5, 2.2, 3.0, 2.7, 2.4, -2.0, 2.9, 3.2 };

    std::cout << "\n>> 2. 初期硬判定ビット（ノイズ混入状態）:\n   ";
    for (double l : L_channel) std::cout << (l < 0 ? 1 : 0) << " ";
    std::cout << "\n";

    std::cout << "\n>> 3. 極限高速化IPP復号器を実行します...\n";
    LdpcDecoderIppUltra decoder(C_rows, R_cols, H);
    std::vector<int> result = decoder.decode(L_channel, 20);

    std::cout << "\n>> 4. 復号完了後の出力系列（エラー訂正完了）:\n   ";
    for (int bit : result) std::cout << bit << " ";
    std::cout << "\n";

    return 0;
}
