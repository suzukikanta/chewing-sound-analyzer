# chewing-sound-analyzer

咀嚼音の録音（WAVファイル）から音響特徴量を抽出する、研究用の小さな解析ツールです。
咀嚼イベント（噛む動作1回分）をエネルギー包絡から自動検出し、ファイル全体の特徴量とイベントごとの特徴量をCSVで出力します。

## 研究背景

本ツールは、音と食・味覚のクロスモーダル知覚に関する研究の一環として開発しました。
食べ物を噛むときの音は、食感やおいしさの感じ方に影響します。研究では、咀嚼音をリアルタイムに変調して提示し、喫食評価（おいしさ・食感などの主観評価）がどう変わるかを検証しています。

そのためには、まず元の咀嚼音がどのような音響特徴を持つのかを定量的に把握する必要があります。本ツールはその第一歩として、録音した咀嚼音から音量・周波数特性・咀嚼のリズムといった特徴量を抽出し、食品間や変調条件間での比較に使える形で出力します。

関連する発表として、2026年9月に日本感性工学会でポスター発表を行いました（リアルタイムに変調させたサラダの咀嚼音が喫食評価に及ぼす影響）。

## できること

- WAVファイル（16bit / 32bit float、モノラル / ステレオ）またはWAVが入ったフォルダを一括解析
- エネルギー包絡による咀嚼イベントの自動検出
- ファイルごとの集計（`summary.csv`）とイベントごとの詳細（`events.csv`）を出力
- 依存関係は NumPy と SciPy のみ

## 使い方

### インストール

```bash
pip install -r requirements.txt
```

### 実行

単一ファイルを解析する場合：

```bash
python analyze_chewing.py examples/test_chewing.wav --out results
```

フォルダ内のWAVをまとめて解析する場合：

```bash
python analyze_chewing.py path/to/wav_folder --out results
```

`--out` を省略すると、結果は `chewing_results/` フォルダに出力されます。

同梱の `examples/test_chewing.wav` は動作確認用の合成音声（一定間隔のバースト音）です。実行すると、7回のイベントが検出されることを確認できます。

## 出力CSVの説明

### summary.csv（ファイルごとの集計）

| 列名 | 説明 |
|---|---|
| `file` | ファイル名 |
| `sr` | サンプリング周波数（Hz） |
| `duration_s` | ファイルの長さ（秒） |
| `rms_dbfs` | ファイル全体のRMS音量（dBFS） |
| `centroid_mean_hz` | スペクトル重心の平均（Hz）。音の明るさの指標 |
| `bandwidth_mean_hz` | スペクトル帯域幅の平均（Hz） |
| `peak_freq_hz` | 平均スペクトルにおけるピーク周波数（Hz） |
| `n_chews` | 検出された咀嚼イベントの回数 |
| `chews_per_min` | 咀嚼レート（回/分） |
| `event_dur_mean_s` / `event_dur_sd_s` | イベント1回の長さの平均 / 標準偏差（秒） |
| `interval_mean_s` / `interval_sd_s` | イベント開始間隔の平均 / 標準偏差（秒） |
| `event_rms_db_mean` | イベント内RMSの平均（dB） |
| `event_centroid_mean_hz` | イベント内スペクトル重心の平均（Hz） |

### events.csv（イベントごとの詳細）

| 列名 | 説明 |
|---|---|
| `file` | ファイル名 |
| `start_s` / `end_s` | イベントの開始・終了時刻（秒） |
| `dur_s` | イベントの長さ（秒） |
| `rms_db` | イベント区間のRMS音量（dB） |
| `centroid_hz` | イベント区間のスペクトル重心の平均（Hz） |

## 抽出特徴量一覧

### 全体の特徴量

- 長さ（`duration_s`）
- RMS音量（`rms_dbfs`）
- スペクトル重心の平均（`centroid_mean_hz`）
- スペクトル帯域幅の平均（`bandwidth_mean_hz`）
- ピーク周波数（`peak_freq_hz`）

### イベント（咀嚼1回ごと）の特徴量

- 回数（`n_chews`）、咀嚼レート（`chews_per_min`）
- 1回の長さの平均・標準偏差（`event_dur_mean_s` / `event_dur_sd_s`）
- 間隔の平均・標準偏差（`interval_mean_s` / `interval_sd_s`）
- イベント内RMSの平均（`event_rms_db_mean`）
- イベント内スペクトル重心の平均（`event_centroid_mean_hz`）

## 解析手法の概要

- フレーム長25ms、ホップ10ms、Hann窓で短時間フーリエ変換を行い、フレームごとのRMS・スペクトル重心・帯域幅を計算します。
- フレームRMSを20ms窓で平滑化してエネルギー包絡とし、ファイル内の最大値から −35dB を閾値として、閾値を超えた区間を咀嚼イベントとして検出します。
- 80ms未満の間隔で近接した検出は1イベントに結合し、30ms未満の短い検出はノイズとして除外します。

これらのパラメータは `analyze_chewing.py` 冒頭の定数で調整できます。

## 依存関係

- Python 3
- NumPy
- SciPy

`requirements.txt` からまとめてインストールできます。

## ライセンス

MIT License（詳細は [LICENSE](LICENSE) を参照してください）
