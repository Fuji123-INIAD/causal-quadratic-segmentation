# 『Causal Approximation for Convex Quadratic Interval Losses』検証ガイド

Yuki Fujita 著、2026年12月25日公開。[alphaXiv AI Track 掲載版 v1](https://www.alphaxiv.org/abs/2612.causal-quadratic-segmentation) · [DOI 10.83249/dtme-3366](https://doi.org/10.83249/dtme-3366) · [BibTeX](CITATION.bib)

DOI は論文を指します。検証コードの版を特定するには、使用した Git コミットも記録してください。

同じ研究系列の論文と検証コードも参照できます。

- [主角法と事前に決めた区間照会](https://www.alphaxiv.org/abs/2612.interval-regression-angles)（[GitHub で検証手順を見る](https://github.com/Fuji123-INIAD/interval-regression-angles)）
- [全データを使うオフライン近似](https://www.alphaxiv.org/abs/2612.offline-regression-transfer)（[GitHub で検証手順を見る](https://github.com/Fuji123-INIAD/offline-regression-transfer)）
- [雑音下で同点を含む最適分割を保存する共通前計算](https://www.alphaxiv.org/abs/2612.common-segmentation-graphs)（[GitHub で検証手順を見る](https://github.com/Fuji123-INIAD/common-segmentation-graphs)）

## 何ができるようになるか

観測が届くたびに、その時点までのデータをどこで区切ればよいかを更新する問題を扱う。例えば、観測値が $0,0,3$、損失が二乗誤差、区間ごとの罰金が $1$ なら、全体を平均 $1$ で近似する費用は $7$、第2観測の後で切る費用は $2$ になる。第3観測の到着時に、既に求めた第2観測までの解を再利用できる。

本稿の要点は、候補となる区切り位置を減らしながら、過去に報告した親をたどって実際に得られる分割の費用を保証することにある。観測がいつ終了しても、その時点の分割を復元できる。ただし、以前の分割が後の分割の冒頭にそのまま残る保証はない。

## 仮定と主結果

「Penalized segmentation of every prefix」の定理では、固定次元 $d$ の非負凸二次関数 $L_t$ が係数で与えられ、各区間のパラメータを独立に選ぶ。特異なヘッセ行列や残差ゼロも許す。最初を含む各区間に一定の罰金 $\lambda>0$ を課し、$0<\varepsilon<1$ とする。

区間の最小損失を $C(i,j]$、接頭辞の最適費用を $F_j$ とすると、到着時に確定する親 $\pi_j<j$ と報告費用 $R_j$ は


$$
R_j=R_{\pi_j}+\lambda+C(\pi_j,j],\qquad
F_j\le R_j\le(1+\varepsilon)F_j
$$


を満たす。入力長の予告は不要で、総時間は
$O_d(n\min\{n,\varepsilon^{-1/2}\log^2(2+1/\varepsilon)\})$、空間は $O_d(n)$ 語。固定次数の重み付き区分多項式回帰も含む。計算量は厳密実数 RAM 上の償却評価であり、各到着時の最大待ち時間や浮動小数点誤差は対象外である。

## 優先して読む証明

1. **候補削減の正当性** — 「Compressing the candidate starts」を最優先に読む。探索用の単調値 $B_j$ と実現費用 $R_j$ を分け、古い候補の削除による追加費用を区間損失で吸収する。全区間について得た比較式を最適分割に沿って足すことが、誤差の累積を抑える鍵となる。
2. **局所近似の根拠** — 「Controlling curvature and minimum costs」から「Bounded variation and additive approximation」へ進む。通常の行列と斉次化行列の符号付きトレースで共通核と費用尺度を制御し、四隅の混合差を二軸の変動量の積で抑える。両軸を幅 $O(\sqrt{\varepsilon})$ で区切れる理由を追う。
3. **因果性と計算量** — 「Causal construction of the matrix search」と「Maintaining the representatives causally」を照合する。活動期間ごとの再構築と、代表候補を格納する配列の併合を別々に集計する。「An exact scalar search」は独立の証明として扱う。

## 人手で確認したい三問

1. 「Cost at removal」で $p=s_{q+2}$ の照会後まで旧群を残すことで、単一観測の損失が大きく跳ねても $A\le\delta C(i,p]$ が成立し、最後の小区間だけを例外として総和を取れるか。
2. 「Common kernel and inverse bound」と「Control of an endpoint cost」で、非可換な特異行列でも共通補空間への制限が正当化され、基準費用ゼロの場合と正の場合の双方で未来の列を見ずに処理を決められるか。
3. 「Number of activity periods」の高々二期間という評価と配列の倍増則から、照会前に廃棄される配列も含めて、主定理の二つの時間上界と線形空間が同じ実装で得られるか。

## 付属コードの検証範囲

`check.py` は有理数演算で、独立な射影による費用、混合差、近似行列の復元、全列挙で求めた最適費用に対する近似保証などを有限例で調べる。`audit_dp` では各入力について空の接頭辞（$j=0$）も検査する。長さ2の入力が2例、長さ8の入力が4種類の次数について各3例なので、接頭辞は $3+3+4\times3\times9=114$ 件となる。各接頭辞で全列挙との比較と親からの費用復元を行い、`result.txt` の両項目にそれぞれ114件と記録する。コードの分割検査は分割統治版を用いる。代表群の削除を伴う主算法やスカラー厳密探索の検証、一般の証明、漸近計算量の認証はできない。

## 著者・検証状況

Yuki Fujita（Independent Researcher、[ORCID 0009-0006-0581-6828](https://orcid.org/0009-0006-0581-6828)）。研究方針を人間が決め、数学的検討、証明、検算、執筆、査読の大部分をAIが行った。著者自身による証明の独立検証と人間の専門査読は未了。先取性は未確定。有限例は一般の証明を保証しない。[役割分担](AI.md)と[利用条件](LICENSING.md)を参照。
