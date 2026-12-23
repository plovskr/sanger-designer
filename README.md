# Sanger Primer Designer

環状プラスミドのサンガーシークエンス確認用プライマーセットを設計するローカルGUIツールです。

SnapGene、GenBank、FASTA、プレーンテキストのいずれかでプラスミド配列を入力し、指定したdepthを満たすように既存プライマーを選択し、不足する場合は新規プライマーを設計します。

## 必要なもの

- Python 3.11以上
- `uv`

依存関係は `uv` で管理します。

```powershell
uv sync
```

## GUIの起動

リポジトリのルートディレクトリで以下を実行します。

```powershell
uv run streamlit run src/sanger_designer/gui.py
```

ブラウザで以下を開きます。

```text
http://localhost:8501
```

終了する場合は、Streamlitを起動したターミナルで `Ctrl+C` を押します。

## 入力ファイル

### プラスミド配列

GUIの `Plasmid sequence` に以下のいずれかをアップロードします。CLIでも同じ形式のファイルを指定できます。

- SnapGene（`.dna`）
- GenBank（`.gb`, `.gbk`）
- FASTA（`.fa`, `.fasta`）
- 配列テキスト（`.txt`）

1ファイルにつき1配列を指定してください。SnapGene、GenBank、FASTAはBiopythonで読み込みます。GenBankは `LOCUS` 行から始まり、`ORIGIN` が1つあるレコードを使用してください。`.txt` は配列だけのテキストに加え、FASTAとGenBankも内容から判別します。

入力はすべて環状として扱います。SnapGeneまたはGenBankで線状と明記されている場合は、警告を表示して処理を続けます。ファイル内の注釈や登録済みプライマーは設計に使用しません。

### 既存プライマーリスト

GUIの `Existing primer lists` に、既存プライマーリストをアップロードできます。複数ファイルを同時に指定できます。

`Use default_primers.txt` を有効にすると、ローカルの標準プライマーリストも併用します。

```text
src/sanger_designer/default_primers.txt
```

このファイルはユーザーが編集するローカル設定ファイルです。Git管理には含めません。存在しない場合、GUIは警告を表示し、標準リストを使わずに処理を続行します。

標準リストとアップロードリストを併用した場合、同じ配列のプライマーが複数存在すると標準リスト側の名前を優先します。アップロードリスト同士では、先に読み込まれたリストの名前を優先します。

## プライマーリスト形式

以下のいずれかの区切り形式を使えます。

```text
primer_name<TAB>sequence<TAB>memo
primer_name,sequence,memo
primer_name;sequence;memo
```

`memo` は省略できます。

ファイル内の区切り文字は統一してください。各データ行は2列（名前、配列）または3列（名前、配列、メモ）です。

メモに区切り文字や改行を含める場合は、CSV形式のダブルクォートで囲みます。メモ内のダブルクォートは2つ重ねて表します。

例:

```text
MyPrimer_F	ACGTACGTACGTACGTACGT	optional memo
MyPrimer_R	TGCATGCATGCATGCATGCA
```

カンマや引用符を含むメモの例:

```text
MyPrimer_F,ACGTACGTACGTACGTACGT,"optional memo, with ""quotes"""
```

## 基本的な使い方

1. `Plasmid sequence` に配列ファイルをアップロードします。
2. 必要に応じて `Existing primer lists` に既存プライマーリストをアップロードします。
3. 標準リストを使う場合は `Use default_primers.txt` を有効にします。
4. `Target depth` を選択します。通常はデフォルトの `2` を使います。
5. プライマーを置きたくない領域がある場合は `Mask regions` に入力します。
6. 新規プライマー名のprefixを変える場合は `New primer prefix` を変更します。
7. `Design primers` を押します。

`Target depth` は必須で、`2`、`3`、`4` のいずれかを選択します。

入力ファイルや設計条件を変更すると、前の結果とダウンロードは初期化されます。新しい条件の結果を得るには、`Design primers` をもう一度押してください。

## マスク指定

マスク領域にはプライマーを結合させません。ただし、マスク領域もリードで読まれる必要があります。

形式:

```text
63..88
63..88,3025..3063
```

環状配列のoriginを跨ぐ指定もできます。

```text
7200..120
```

## 詳細設定

`Advanced settings` では以下を変更できます。

- Read length
- Noisy bases from primer
- Minimum binding gap
- Preferred pair min/max
- Primer length min/max
- Tm min/max
- GC min/max

通常はデフォルト値のままで使えます。

有効なリード長（`Read length - Noisy bases from primer`）がプラスミド全長以上の場合、そのリードは全周をカバーしたものとして扱います。複数周にわたる長さでも、1本のプライマーによるdepthへの寄与は各位置で1です。

## 結果の見方

### Overview

設計が成功したか、最低depth、使用プライマー数を確認できます。プライマーリストとdepthレポートを `.txt` としてダウンロードできます。

### Depth

各塩基位置のdepthを線グラフで表示します。赤い領域があれば、指定depthを満たしていない不足領域です。

### Placement

プライマーの結合位置とリードで読まれる範囲を直線上に表示します。

- 右向き三角: Forward
- 左向き三角: Reverse
- 点線: プライマー近傍のノイズ領域
- 太いバー: 採用されるリード範囲

### Primers

採用されたプライマーを表で確認できます。既存プライマーと新規設計プライマーで絞り込みできます。

### Report

結果概要と実行時パラメータをテキストで確認できます。

## サポートバンドル

IssueやPull Requestで再現情報を共有するために、`Overview` からサポートバンドルをzip形式でダウンロードできます。

バンドルにはプライマー配列と、アップロードした配列ファイルが元の形式で含まれます。共有前にSnapGeneやGenBankの注釈、メモ、登録済みプライマーも確認してください。

バンドルには以下の情報が含まれます。

- 実行時の設定値
- `defaults.py` のデフォルト値
- `default_primers.txt` の内容
- アップロードしたプラスミド配列
- アップロードした既存プライマーリスト
- マージ後の既存プライマーリスト
- 採用プライマーリスト
- depthレポート
- positionごとのdepthCSV
- 実行ログと警告

## 出力

出力プライマーリストは以下の情報を含みます。

- プライマー名
- 配列
- メモ欄: 入力メモ（指定時）、position、direction、binding、cover

出力のメモ欄は常にダブルクォートで囲みます。メモ内の区切り文字・改行・引用符を保持するため、読み戻す際もCSV形式の引用符に対応した処理を使ってください。

最終出力には、Tm値、GC含有率、既存/新規の区別は含めません。

## トラブルシュート

### `default_primers.txt` が見つからない

`Use default_primers.txt` が有効で、以下のファイルが存在しない場合に警告が出ます。

```text
src/sanger_designer/default_primers.txt
```

標準リストを使いたい場合は、この場所にプライマーリストを作成してください。標準リストを使わない場合は、チェックを外すか、`Existing primer lists` に任意のリストをアップロードしてください。

### depthを達成できない

マスク、ユニーク性、Tm/GC、プライマー間隔の制約により、指定depthを達成できないことがあります。その場合でも、ツールは最大限の候補セットと不足領域を返します。

### 起動できない

依存関係が不足している可能性があります。

```powershell
uv sync
uv run streamlit run src/sanger_designer/gui.py
```

## 現在の制限

- 入力配列は環状プラスミドとして扱います。
- SnapGeneとGenBankの注釈は設計に使用しません。
- ユニーク性判定は完全一致ベースです。
- 曖昧塩基は想定していません。

## テスト

```bash
uv run --locked pytest
```

配列ファイルの読み込み、入力変更時の結果初期化、環状配列のdepth、プライマーメモの入出力を検証します。テストは合成配列を使い、標準プライマー一覧がない環境でも実行できます。

## License

This project is licensed under the GNU General Public License v2.0 only. See `LICENSE`.

This project depends on third-party packages including Biopython, primer3-py, Streamlit, and Plotly. Third-party packages are distributed under their respective licenses.

