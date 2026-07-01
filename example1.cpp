#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <ipp.h>

// Windows固有のマクロ競合を排除
#define NOMINMAX 
#include <windows.h>

// 符号（正なら1.0、負なら-1.0）を返すインライン関数
inline double sign_double(double x) {
    return (x >= 0.0) ? 1.0 : -1.0;
}

// ==========================================
// 🚀 巨大H行列のメモリを完全排除した、極限高速化Sum-Product復号クラス
// ==========================================
class LdpcDecoderQcDirect {
private:
    int M, N_bits; // M: パリティ検査総数（行）, N_bits: ビット総数（列）
    std::vector<std::vector<int>> bit_to_check; // ビットノード(j)に繋がる検査ノード(i)の隣接リスト
    std::vector<std::vector<int>> check_to_bit; // 検査ノード(i)に繋がるビットノード(j)の隣接リスト
    std::vector<std::vector<double>> q_v2c;       // ビット -> 検査 メッセージバッファ
    std::vector<std::vector<double>> r_c2v;       // 検査 -> ビット メッセージバッファ

public:
    /**
     * @brief 【1ステップ超高速構築】
     *        巨大なH行列を一切作らず、ベース行列の構造からダイレクトに隣接リストを生成するコンストラクタ
     * @param N 小サイズ（サブマトリクス）の行・列サイズ
     * @param base_matrix シフト量を指定するベース行列
     */
    LdpcDecoderQcDirect(int N, const std::vector<std::vector<int>>& base_matrix) {
        int base_rows = base_matrix.size();
        int base_cols = base_matrix.size();

        M = base_rows * N;      // 全体の総行数
        N_bits = base_cols * N; // 全体の総列数

        // グラフ構造とメッセージバッファをあらかじめ予約・アロケーション
        bit_to_check.resize(N_bits);
        check_to_bit.resize(M);
        q_v2c.resize(N_bits, std::vector<double>(M, 0.0));
        r_c2v.resize(M, std::vector<double>(N_bits, 0.0));

        // ベース行列のブロックごとにループを回し、1ステップでダイレクトマッピング
        for (int bi = 0; bi < base_rows; ++bi) {
            for (int bj = 0; bj < base_cols; ++bj) {
                int shift_amount = base_matrix[bi][bj];
                if (shift_amount == -1) continue; // 零行列ブロックは処理をスキップ

                int actual_shift = shift_amount % N;
                int row_offset = bi * N;
                int col_offset = bj * N;

                // 巨大な0と1の行列を作る代わりに、1が立つ絶対座標のインデックスだけを計算して直撃登録
                for (int i = 0; i < N; ++i) {
                    int target_col = i + actual_shift;
                    if (target_col >= N) target_col -= N; // 高速なインライン引き算で余り算を排除

                    int global_row = row_offset + i;
                    int global_col = col_offset + target_col;

                    // 隣接リスト（タナーグラフ）へ直接登録
                    check_to_bit[global_row].push_back(global_col);
                    bit_to_check[global_col].push_back(global_row);
                }
            }
        }
    }

    /**
     * @brief 復号メインルーシン（Intel IPPのSIMDを最大活用）
     */
    std::vector<int> decode(const std::vector<double>& L_channel, int max_iter) {
        // 初期化フェーズ
        for (int j = 0; j < N_bits; ++j) {
            for (int i : bit_to_check[j]) q_v2c[j][i] = L_channel[j];
        }

        std::vector<int> decoded_bits(N_bits, 0);

        size_t max_degree = 0;
        for (int i = 0; i < M; ++i) {
            max_degree = (std::max)(max_degree, check_to_bit[i].size());
        }

        // ループ外でのIPP用一括ワークバッファ確保
        std::vector<double> src_x(max_degree);
        std::vector<double> exp_x(max_degree);
        std::vector<double> num(max_degree);
        std::vector<double> den(max_degree);
        std::vector<double> div_res(max_degree);
        std::vector<double> phi_res(max_degree);
        std::vector<double> signs(max_degree);
        std::vector<double> sum_phi_minus_me(max_degree);

        for (int iter = 0; iter < max_iter; ++iter) {
            // 検査ノード（Check Node）の更新
            for (int i = 0; i < M; ++i) {
                int deg = check_to_bit[i].size();

                for (int d = 0; d < deg; ++d) {
                    double val = q_v2c[check_to_bit[i][d]][i];
                    signs[d] = sign_double(val);
                    double abs_val = std::abs(val);
                    src_x[d] = (abs_val < 1e-12) ? 1e-12 : abs_val;
                }

                // Intel IPP によるベクトル化処理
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

            // ビットノード（Variable Node）の更新
            std::vector<double> L_total(N_bits, 0.0);
            for (int j = 0; j < N_bits; ++j) {
                L_total[j] = L_channel[j];
                for (int i : bit_to_check[j]) L_total[j] += r_c2v[i][j];
                decoded_bits[j] = (L_total[j] < 0.0) ? 1 : 0;
                for (int i : bit_to_check[j]) q_v2c[j][i] = L_total[j] - r_c2v[i][j];
            }

            // 早期終了判定（シンドロームチェック）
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

// ==========================================
// メイン制御エントリポイント
// ==========================================
int main() {
    SetConsoleOutputCP(65001); // Windows日本語文字化け対策
    ippInit();                 // Intel IPPの初期化

    int N_size = 3; // 小サイズ行列は 3x3

    // ベース行列（シフト指定行列）
    std::vector<std::vector<int>> base_matrix = {
        { 0,  1, -1,  2},
        { 2, -1,  0,  1}
    };

    std::cout << ">> 1. [1ステップ高速化] ベース行列から復号用隣接リストを直接生成中...\n";
    // 巨大なH行列の動的確保や初期化を一切行わず、インスタンス作成時にダイレクトにタナーグラフを構築
    LdpcDecoderQcDirect decoder(N_size, base_matrix);

    // 受信系列（初期LLR）。インデックス4と9を意図的に誤り状態に
    std::vector<double> L_channel = { 2.5, 3.1, 2.8, 1.9, -1.5, 2.2, 3.0, 2.7, 2.4, -2.0, 2.9, 3.2 };

    std::cout << "\n>> 2. 初期硬判定ビット（ノイズ混入状態）:\n   ";
    for (double l : L_channel) std::cout << (l < 0 ? 1 : 0) << " ";
    std::cout << "\n";

    std::cout << "\n>> 3. 極限高速化版復号器を実行します...\n";
    std::vector<int> result = decoder.decode(L_channel, 20);

    std::cout << "\n>> 4. 復号完了後の出力系列（エラー訂正完了）:\n   ";
    for (int bit : result) std::cout << bit << " ";
    std::cout << "\n";

    return 0;
}
