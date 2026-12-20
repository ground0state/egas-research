# EGAS 計算・研究ノート再現パッケージ

2026-12-19 作成、2026-12-20 追補

## 査読対応と再現確認（2026-12-20、v1.1）

タイトルを維持し、凸性・零テンソル・固定三角形の係数体を訂正した。第4節に有限次数の一様誤差と閾値格子の評価、第5節に個別パラメータでの下界を追加した。文献は初出順のIEEE形式とし、オンライン資料の版と参照日時をJSTで記載した。公開済みのv1.0タグとZenodo記録は変更していない。

- Python 3.12.16、SymPy 1.14.0、NumPy 2.3.5、SciPy 1.17.0。READMEの5本の検算を実行。生成元スクリプトを別々の作業ディレクトリで引数4と6で実行し、既存JSONとバイト単位で一致した。
- 先頭単項式証明書と検証器は [109e017cb649](https://github.com/ground0state/egas-research/tree/109e017cb64916dc7f24f17629fffc1fe94047b7) に固定。生成元データから整数行消去で再構成する。実行結果は [検算ログ](results/verify_initial_ideals.log) に収録した。
- 英語はpdfLaTeXで3回処理。日本語はLuaTeX-jaが未導入のため作業用コピーをarticle、XeLaTeX、Noto CJK JPで3回処理（38ページ）。代替組版では斜体の代替と行揃えの警告がある。原稿のクラスはltjsarticleを維持した。

## 論文と最新の研究ノート（2026-12-20）

- [EGAS_paper.pdf](EGAS_paper.pdf) / [EGAS_paper.tex](EGAS_paper.tex)：英語論文（リポジトリ版 v1.1、22ページ、pdfLaTeX ビルド済み）。
- [EGAS_research_notes.tex](EGAS_research_notes.tex)：日本語研究ノート。「元のEGASの全適用範囲への厳密な一般化」節に全証明・先行研究との比較を収録。
- [W4_price_extension.tex](W4_price_extension.tex)：4体の続編。最新の一般化は本編追補および論文を参照。

論文の独立した貢献は次の3項目です。

1. **全適用範囲の選択・拡張**：標数ごとの可算代数閉体と有理有限台の配置から辞書式に選択し、任意の係数体、任意の実ヒルベルト空間、任意の有限次元ファイバーへ拡張。選択族の低価格集合は種の低価格集合のイデアルの零集合として定義され、有限個の斉次方程式の存在が従う。
2. **一般の単一極限表示**：任意標数では商空間ランクに基づく代数的表示、複素係数では任意のEGAS点の正のレプリカ演算子の期待値表示。元のEGAS存在定理を入力とし、未知の点を指定しない選択規則を構成する。有限時間の有効計算は未確立。
3. **正方形4量子ビットの具体的結果**：選択族の超越パラメータの厳密価格、W3/W4の普遍下界、3つの厳密低価格集合と最小生成元数、同期置換射影、切り詰め価格および3コピーの零・非零判定。有限試行での確実な分類や、全価格域のスペクトル点の明示的数値計算は主張しない。

論文序論と日本語ノートに EGAS 原論文、Christandl らの代数的閉性、Wu らの円錐の多コピー射影、Brun、Leifer–Linden–Winter、Harrow–Montanaro、Jensen、四体不変式・接多様体の先行研究への引用と差分を収録。既知の射影自体、不変式自体、W軌道閉包自体を新規とはしない。

再現:

```sh
pdflatex -interaction=nonstopmode -halt-on-error EGAS_paper.tex
pdflatex -interaction=nonstopmode -halt-on-error EGAS_paper.tex
python code/verify_low_price.py
python code/verify_symbolic.py
python code/verify_bound_intervals.py
```

3本の検算は今回再実行して成功し、`results/paper_verify_*.log` に保存。既存の保存コードとデータは変更なし。過去の生成元・Hilbert分子の再計算は保存済み記録を参照。

## 目的

単位正方形に置いた複素4量子ビットのEGAS価格を、テンソル成分・価格集合・
レプリカ置換演算子で具体化する検討記録。原定理全体を新たに証明したものではありません。
原稿の各節には厳密な証明、厳密な代数計算、数値探索、未証明の仮説の区別があります。

* `EGAS_research_notes.tex` : UTF-8 の日本語 LaTeX 原稿。画像・外部表・参考文献ファイルへの依存なし。
* `code/` : これまでの対話で実際に使用したPythonスクリプト9本（内容変更なし）と今回追加した検算1本。
* `results/` : 元の保存JSON 9本、今回の検算および再計算記録。生成元が全て文字列で収録されています。
* `reference/` : 以前提供された SpectralFlatLaw.lean と Apache 2.0 LICENSE 原文。今回作成したコードではありません。
* `MANIFEST.sha256` : アーカイブに入れたファイルのハッシュ（マニフェスト自体は対象外）。

## 続編：W状態とGHZ状態の分離（2026-12-19）

- [W_GHZ_extension.tex](W_GHZ_extension.tex)：同時資源抽出の証明、W状態の新しい下限 1.587754887、GHZ型縮約検出の階数20射影、更新した価格演算子。
- [code/egas_w_ghz_extension.py](code/egas_w_ghz_extension.py)：最適化、四次多項式20個の厳密内積計算、有限ハッシュ抽出の直接検証。
- [results/egas_w_ghz_extension.json](results/egas_w_ghz_extension.json)：全四次係数、正確な射影期待値、抽出率、有限計算結果。

再実行（JSONを更新します）:

```sh
python code/egas_w_ghz_extension.py
```

3点のワイヤー価格だけを満たすスペクトル点のクラスでは新しい下界が最小値。
全平面への整合性は追加条件であり、W状態の真のEGAS価格の厳密値や
GHZとの厳密不等号は一般には未証明。前のノートは当時の記録として保持しました。

## 続編第3編：W4の同時抽出とGHZ縮約零集合（2026-12-19）

- [W4_price_extension.tex](W4_price_extension.tex)：四体・三体共有ラベルの同時抽出によるW4価格の下界 1.645815375、真正4体のW4への退化、GHZ縮約零集合の正規形、W4軌道閉包の代数的特徴付け、更新レプリカ射影。
- [code/egas_four_body_extension.py](code/egas_four_body_extension.py)：Cayley係数、正規形への局所変換、平坦化行列式、射影Gram行列の厳密計算と有限ハッシュ検査。
- [results/egas_four_body_extension.json](results/egas_four_body_extension.json)：厳密計算・数値下界・有限誘導制限の記録。

再実行（結果JSONを更新します）:

```sh
python code/egas_four_body_extension.py
```

4地点の局所ランクが全て2なら価格は少なくとも 1.645815375。
真のW3、W4価格の厳密値・GHZとの厳密な不等号、選択点の計算可能性は未確立です。
スペクトル点そのものの数学的な極限構成については次の追補を参照。
正規形の分類は複素4量子ビットに限定します。

## 先行追補：整合的スペクトル点の辞書式選択と4体系の厳密解（2026-12-20）

以下は平面・複素係数への拡張時点の記録です。一般構成は冒頭の最新追補により全適用範囲へ拡張済み。

- [EGAS_research_notes.tex](EGAS_research_notes.tex) の本編および [W4_price_extension.tex](W4_price_extension.tex) の第3編追補を更新。
- 原論文の存在定理を前提に、可算な全配置・テンソルの閉制約を辞書式に満たす一点を選ぶ。全公理を同時に満たす数学的な極限定義である。
- 代数的数から複素数への拡張と、有理座標から実平面への拡張の保存証明、および選択点の低価格集合からの一般レプリカ表示を追記。
- 選択・拡張した価格系について、四体族 `T_t = |0000> + |1111> + t(|0101> + |1010>)` は超越数パラメータで厳密に `H(T_t) = 2√2`。固定された最大値未満の価格閾値での例外集合は有限（選択点では代数的数のみ）。個々の代数的パラメータに対する等号は未判定。
- 先行の低価格イデアル計算（生成元数 55/0、19/16、1/160）、全レプリカ数の同期置換射影、および `H_low(T) = min(H(T), γ₀)` の厳密な切り詰め表示を再整理。初期の下限 γ₀ = 1.567629045 とその後の改善値を区別。
- 漸近ランクの最大値関数と辞書式選択点の同一性、任意の閾値・フォーマットの生成元抽出、具体的な計算可能性・収束率、個別の未知価格は未確立。従来の有限射影による下界とは別の構成。今回、Groebner基底の再計算は実施していない。

## TeX のビルド

LuaLaTeX + LuaTeX-ja の日本語環境を想定しています。TeX Live の日本語コレクション
(collection-langjapanese) と amsmath, amssymb, amsthm, mathtools,
geometry, booktabs, longtable, hyperref, xcolor が必要です。

```sh
latexmk -lualatex -interaction=nonstopmode -halt-on-error EGAS_research_notes.tex
# または目次・相互参照のため2回:
lualatex -interaction=nonstopmode -halt-on-error EGAS_research_notes.tex
lualatex -interaction=nonstopmode -halt-on-error EGAS_research_notes.tex
```

この作業環境には LuaTeX-ja と使用可能な LuaLaTeX フォーマットがなかったため、日本語原稿のPDFへのコンパイルは未確認です（英語論文はコンパイル済み）。
TeXの環境タグ・波括弧・数式区切り・相互参照・引用参照を静的に検査しました。

## Python 環境

今回の環境: Python 3.12.16、NumPy 2.3.5、SciPy 1.17.0、SymPy 1.14.0。
Linux の Python 3.12 を想定します。仮想環境を使う場合:

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

### 手軽な検算（新規）

アーカイブを展開し、そのルートから実行:

```sh
python code/verify_low_price.py
```

厳密な低価格集合の生成元をペアごとのパラメータ表示に代入し、消滅を有理数上で検査します。
記録された Hilbert 分子を閉形式から計算したものと比較し、レプリカの射影階数を計算します。
さらに2コピーの swap 射影を直接作用させ、期待値の理論式を数値的に照合します。
これは原定理そのものの証明や全てのグレブナー基底を計算し直すテストではありません。

### 代数計算（厳密演算）

以下の元コードは、実行時のカレントディレクトリに同名のJSONを書き出します。
元のデータを保全するため **別のディレクトリ** で実行してください。

```sh
mkdir -p rerun
cd rerun
python ../code/egas_low_price_ideals.py
python ../code/egas_low_price_generators.py 4
python ../code/egas_low_price_generators.py 6
```

* ideals: 隣接4ペアの19個の二次式だけによるイデアル。真の消滅イデアルのHilbert級数との差を検出します。
* generators 4: 二次19個と三次16個。全消滅イデアル。
* generators 6: 二次1個と三次160個。全消滅イデアル。
* gen4/gen6 の `hilbert_numerator` と `expected_numerator` の完全一致は、全次数での検証です。
* 引数 4 および 6 はペア集合の要素数です（レプリカ数ではありません）。
* SymPy の Groebner 基底計算には時間がかかる場合があります。
* 原稿作成時に上記3コマンドを再実行し、3本の出力JSONが全項目で元のJSONと完全一致しました。再実行ログも results/ に収録しています。

### 浮動小数点による数値探索

同じ rerun ディレクトリにて、必要な実験のみ個別に実施してください。

```sh
python ../code/egas_experiment.py
python ../code/egas_diagonal.py
python ../code/egas_full_seeded.py
python ../code/egas_noncommutative.py
python ../code/egas_twist_orbits.py 2 3 4 5 6
python ../code/egas_twist_blocks.py 3 4 6 7 8
python ../code/egas_twist_rank.py 2 3 4 5 6
```

ファイルによっては数時間程度の実行時間や大きなメモリを必要とし、PC環境に依存します。
特にレプリカ次元 n=8 と一般フィルタ n=4 は重くなり得ます。
元のコードには固定された乱数種と初期値が含まれますが、ライブラリのバージョン、BLAS、
浮動小数点の誤差や最適化の収束判定によって結果が異なることがあります。
時間計測のフィールドは比較対象にしないでください。
保存値は得られた目的関数の値であり、スペクトル点の値や大域最適性の証明ではありません。
`egas_noncommutative.py` は標準出力のみで、過去のJSONファイルはありません。

### 元の主な結果ファイル

* `egas_results.json` : n=1,2,3 での局所行列探索
* `egas_diagonal_results.json` : n=2,3,4,5,6,8 での対角行列探索
* `egas_seeded_results.json` : 既知積解からの一般行列探索
* `egas_twist_orbits_results.json`, `egas_twist_blocks_results.json`, `egas_twist_rank_results.json` :
  n, t, r の格子、期待値から計算したH、ブロック数
* `egas_low_price_ideals_results.json` : 19二次式だけの計算、Hilbert関数の不一致
* `egas_low_price_gen4.json`, `egas_low_price_gen6.json` : 生成元の完全な列とHilbert級数の一致

補足: 低価格の新規演算子は非可換カットの幾何平均の数値実験とは別の構成です。
その極限は `min(H, gamma)` であり、真のスペクトル点の全体構成ではありません。
一般の非可換幾何平均が加重カットランクに収束するという主張も本ノートでは未証明として扱っています。

## 参考文献

OpenAI, Euclidean geometry in the asymptotic spectrum of tensors, 2026-11-24.
https://github.com/openai/math/tree/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026

Dür, Vidal, Cirac, Three qubits can be entangled in two inequivalent ways, Phys. Rev. A 62, 062314 (2000).
https://doi.org/10.1103/PhysRevA.62.062314

The tensor as an informational resource (2024), W-state asymptotic subrank.
https://pmc.ncbi.nlm.nih.gov/articles/PMC11464988/
