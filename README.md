# Collatz Dynamics

[Issue #1 の設計 v1.0](https://github.com/kaznaritanaka-ctrl/Collatz-Dynamics/issues/1#issuecomment-7489424968) に基づき、固定 B ビットの奇数を対象に、計算予算内で大きな増加倍率を見つける手法を比較する。Python 3.10 以降（標準ライブラリのみ）。すべての例はリポジトリのルートで実行する。

[初回の全数照合・探索・打ち切り監査の結果](results/README.md) に、B=16,20,24 の真値、B=20 の20シード比較、検証範囲と残作業をまとめた。

## P0 の評価器と逆変換

`collatz.trajectory.reference(n, k)` は標準写像 C を一歩ずつ、`evaluate(n, k)` は短縮写像 T を一歩ずつ進める。初期値と初回の 1 を含める。C の奇数操作の中間値も C のピークに含める。ピーク位置は各写像で最初に到達したステップ、σ は初期値未満への最初の C ステップ、τ は初回の 1 までの C ステップ。任意の上限 `limit` は T ステップ単位で、未完なら観測ピークは下限、τ は未確定となる。

ブロックでは k=B−1 とする。x は前半の終点、prefix_peak は前半の T ピーク、tail_peak は x 以降の T ピーク。1 に早く到達した場合はそこで前半を終了する。L=log₂(H_T/n)、E=log₂(H_T/prefix_peak)、F=log₂(tail_peak/x)。順位と閾値判定は整数で比較し、対数値は表示・集計に使う。軌道の整数は JSON で十進文字列として保存する。

`collatz.parity` に逐次逆変換、ラン逆変換、偶数位置の DFS がある。逆変換の代数的偶奇列は長さ k まで定義し、軌道測定の初回 1 停止とは区別する。DFS は前置部の状態を共有し、各葉の初期値と終点を返す。

### テストと C 経路

```sh
python -m unittest discover -s tests -v
mkdir -p build
clang -std=c2x -O3 -Wall -Wextra -Werror -shared -fPIC native/orbit.c -o build/orbit.so
COLLATZ_NATIVE=build/orbit.so python -m unittest discover -s tests -v
```

Windows PowerShell では以下でビルドと差分テストを実行できる。

```powershell
New-Item -Force -ItemType Directory build
clang -std=c23 -O3 -Wall -Wextra -Werror -shared native/orbit.c -o build/orbit.dll
$env:COLLATZ_NATIVE = (Resolve-Path build/orbit.dll).Path
python -m unittest discover -s tests -v
```

C23 の `_BitInt(576)` をサポートする Clang を使う。64 ビットと 576 ビット（設計の B=256 での幅）の固定幅を特殊化し、中間値 3n+1 の演算前にあふれを検出する。幅が足りないときは Python 任意精度整数で初めから再評価する。C 経路を使ったかどうかは `Native.checked(...).backend` で確認できる。

## P1 の全数検証と較正

```sh
python -m collatz.experiments census --bits 16 --database b16.sqlite --output b16.json
python -m collatz.experiments census --bits 20 --native build/orbit.so --database b20.sqlite --output b20.json
python -m collatz.experiments audit-delta --bits 20 --database b20.sqlite --gain 256 --deltas 4 8 12 --output delta20.json
```

全数検証は各初期値について独立な C 写像の参照実装とすべての計測フィールドを照合する。`--no-audit` で全件照合を省く場合も、最大倍率と最大ピークの代表を参照実装で検算する。SQLite はブロックごとに分ける。中断後は同じデータベースと設定で再実行し、最後の確定チャンクの次から再開できる。各行は初期値、H_T、H_C、厳密な倍率。ピーク別の最小初期値は `SELECT ht, MIN(n) FROM samples GROUP BY ht` で取り出せる。倍率の比較は独自の整数交差積照合順序 `ratio` を使う。

出力は真の最大値、nearest-rank 分位点、ピークの重複度分布、L≥4,…,12 の生存数。20 件以上の閾値について log₂生存率を L に線形回帰し、裾の指数と定数 C を記述する。入れ子の閾値であり、回帰はモデルの記述的な較正である。各幅の件数は 2^(B−2)。16→20→24 の所要時間と保存量を確認してから 28 に進む。

`collatz.screen.screen` は前半の正確なピークを含み、後半を同一偶奇のランごとに進める。S1 は y < (x >> δ) で LOWER、S2 は既知上界と観測ピークの両方が閾値未満のとき BOUNDED、それ以外は 1 で EXACT。S1 の捕捉率は既知の全数データと照合して測る。S2 の厳密不等式は同点を残す。

## 探索と母集団推定

```sh
python -m collatz.experiments bench --bits 20 --budget 1024 --gain 256 --seeds 0 1 2 3 4 --output bench20.json
python -m collatz.experiments estimate --bits 20 --budget 1024 --gain 256 --seeds 0 1 2 3 4 --output m2-20.json
```

A0 は固定幅の奇数を復元抽出する。M1 は d の昇順に、完全な層を辞書順で列挙し、最終部分層は組み合わせ順位を一様に非復元抽出する。各初期値を逐次逆変換し、A0 と同じ Python の T 評価器で 1 まで評価する。seed・候補予算を同時に固定すると再現する。M1 の部分層は指定予算に依存する。

生成と収集を含む実時間、評価回数、標準換算ステップ、逆変換ステップ、事前指定した倍率に初めて届いた評価の完了時点を記録する。独立な勝者再検算は探索タイマーの外で行う。改善点と最後の点を保存し、全試行が消化できた共通予算上の曲線を再構成する。各点の中央値・四分位点にはその時点で評価を完了した試行数を添える。打ち切りを使わず、初期値の重複と同じピークへの合流を別々に集計する。

M2 は独立した推定コマンド。先頭パリティを奇数に固定し、残りを p=0.75 または 0.85 で生成する。一様成分を 10% 混ぜ、全混合分布に対する尤度比を各復元抽出に適用する。重複を含む全標本から裾確率、ESS、自己正規化した重み付き経験分位点、重み付き指示変数の標本分散と 95% Hoeffding 区間を出す。重みが最大 10 という上界を使うので、稀な事象や少数標本では区間が広い。

### 記録表の出典と範囲

`collatz/path_records.tsv` の初期値は [OEIS A006884 の数表](https://oeis.org/A006884/b006884.txt)（[OEIS の利用条件](https://oeis.org/wiki/The_OEIS_End-User_License_Agreement)）から取得し、ピークを標準写像で再計算した。OEIS の添字は 1 始まりで、末尾の第 98 項は Bařina の #97 に対応する。厳密上界を使う範囲は [Bařina の記録表](https://pcbarina.fit.vutbr.cz/path-records.htm) の x < 2^71 に限定する。累積短縮ピークは max(x, ⌊累積標準ピーク/2⌋) で求める。#98・#99 は [Göransson の報告](https://collatz.talonsystems.no/)を別状態で収録し、S2 の検索対象から除く。各軌道の検算と、小さい全初期値に対する記録性の独立再検証は別の作業である。

```sh
curl -fsS https://oeis.org/A006884/b006884.txt -o b006884.txt
python tools/import_records.py b006884.txt
```
