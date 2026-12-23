# -*- coding: utf-8 -*-
"""
咀嚼音の音響特徴抽出スクリプト
使い方:
  python analyze_chewing.py <wavファイル or フォルダ> [--out 結果フォルダ]

出力:
  summary.csv ... ファイルごとの特徴量（全体＋イベント集計）
  events.csv  ... 咀嚼イベントごとの特徴量

抽出する特徴量:
  全体: 長さ(duration_s), RMS(dBFS), スペクトル重心の平均(centroid_mean_hz),
        ピーク周波数(peak_freq_hz), 帯域幅の平均(bandwidth_mean_hz)
  イベント（エネルギー包絡で検出した咀嚼1回ごと）:
        回数(n_chews), 咀嚼レート(chews_per_min),
        1回の長さの平均/標準偏差(event_dur_mean_s / _sd),
        間隔の平均/標準偏差(interval_mean_s / _sd),
        イベント内RMSの平均(event_rms_db_mean), イベント内重心の平均(event_centroid_mean_hz)
依存: numpy, scipy のみ。wav(16bit/32float, mono/stereo)対応。
"""
import argparse, csv, math, sys
from pathlib import Path
import numpy as np
from scipy.io import wavfile
from scipy.signal import get_window

FRAME_MS = 25.0      # スペクトル解析のフレーム長
HOP_MS = 10.0        # フレームのホップ
ENV_WIN_MS = 20.0    # 包絡の平滑化窓
THRESH_DB = -35.0    # イベント検出の閾値（ファイル最大RMSからの相対dB）
MIN_EVENT_MS = 30.0  # これより短い検出はノイズとして除外
MIN_GAP_MS = 80.0    # この間隔未満の検出は1イベントに結合

def load_mono(path):
    sr, data = wavfile.read(path)
    if data.dtype == np.int16:
        x = data.astype(np.float64) / 32768.0
    elif data.dtype == np.int32:
        x = data.astype(np.float64) / 2147483648.0
    elif data.dtype == np.uint8:
        x = (data.astype(np.float64) - 128.0) / 128.0
    else:
        x = data.astype(np.float64)
    if x.ndim == 2:
        x = x.mean(axis=1)
    return sr, x

def frame_signal(x, sr, frame_ms=FRAME_MS, hop_ms=HOP_MS):
    fl = int(sr * frame_ms / 1000)
    hop = int(sr * hop_ms / 1000)
    if len(x) < fl:
        x = np.pad(x, (0, fl - len(x)))
    n = 1 + (len(x) - fl) // hop
    idx = np.arange(fl)[None, :] + hop * np.arange(n)[:, None]
    return x[idx], fl, hop

def spectral_features(x, sr):
    frames, fl, hop = frame_signal(x, sr)
    win = get_window('hann', fl)
    spec = np.abs(np.fft.rfft(frames * win, axis=1))
    freqs = np.fft.rfftfreq(fl, 1.0 / sr)
    total = spec.sum(axis=1, keepdims=True)
    total[total == 0] = 1e-12
    centroid = (spec * freqs).sum(axis=1) / total[:, 0]
    bw = np.sqrt((spec * (freqs - centroid[:, None]) ** 2).sum(axis=1) / total[:, 0])
    rms = np.sqrt((frames ** 2).mean(axis=1))
    peak = freqs[np.argmax(spec.mean(axis=0))]
    return {
        'frame_rms': rms, 'frame_centroid': centroid, 'frame_bw': bw,
        'hop': hop, 'peak_freq_hz': float(peak),
    }

def detect_events(frame_rms, sr, hop):
    # 包絡（フレームRMS）を平滑化し、閾値を超えた区間をイベントとする
    win = max(1, int(ENV_WIN_MS / HOP_MS))
    env = np.convolve(frame_rms, np.ones(win) / win, mode='same')
    peak = env.max()
    if peak <= 0:
        return []
    thr = peak * (10 ** (THRESH_DB / 20.0))
    above = env > thr
    events = []
    start = None
    for i, a in enumerate(above):
        if a and start is None:
            start = i
        elif not a and start is not None:
            events.append([start, i])
            start = None
    if start is not None:
        events.append([start, len(above)])
    # 近いイベントを結合
    merged = []
    min_gap = MIN_GAP_MS / HOP_MS
    for ev in events:
        if merged and ev[0] - merged[-1][1] < min_gap:
            merged[-1][1] = ev[1]
        else:
            merged.append(ev)
    # 短すぎるものを除外し、秒に換算
    min_len = MIN_EVENT_MS / HOP_MS
    out = []
    for s, e in merged:
        if e - s >= min_len:
            out.append((s * hop / sr, e * hop / sr, s, e))
    return out

def dbfs(rms):
    return 20.0 * math.log10(rms) if rms > 0 else -120.0

def analyze(path):
    sr, x = load_mono(path)
    dur = len(x) / sr
    sf = spectral_features(x, sr)
    voice = sf['frame_rms'] > 0
    file_rms = float(np.sqrt((x ** 2).mean()))
    events = detect_events(sf['frame_rms'], sr, sf['hop'])
    ev_rows = []
    for (t0, t1, f0, f1) in events:
        seg = x[int(t0 * sr):int(t1 * sr)]
        ev_rows.append({
            'file': path.name, 'start_s': round(t0, 3), 'end_s': round(t1, 3),
            'dur_s': round(t1 - t0, 3),
            'rms_db': round(dbfs(float(np.sqrt((seg ** 2).mean()))) if len(seg) else -120.0, 2),
            'centroid_hz': round(float(sf['frame_centroid'][f0:f1].mean()), 1) if f1 > f0 else '',
        })
    summary = {
        'file': path.name, 'sr': sr, 'duration_s': round(dur, 3),
        'rms_dbfs': round(dbfs(file_rms), 2),
        'centroid_mean_hz': round(float(sf['frame_centroid'][voice].mean()), 1) if voice.any() else '',
        'bandwidth_mean_hz': round(float(sf['frame_bw'][voice].mean()), 1) if voice.any() else '',
        'peak_freq_hz': round(sf['peak_freq_hz'], 1),
        'n_chews': len(ev_rows),
        'chews_per_min': round(len(ev_rows) / dur * 60, 1) if dur > 0 else '',
    }
    if ev_rows:
        durs = np.array([r['dur_s'] for r in ev_rows])
        starts = np.array([r['start_s'] for r in ev_rows])
        ivals = np.diff(starts)
        summary.update({
            'event_dur_mean_s': round(float(durs.mean()), 3),
            'event_dur_sd_s': round(float(durs.std()), 3),
            'interval_mean_s': round(float(ivals.mean()), 3) if len(ivals) else '',
            'interval_sd_s': round(float(ivals.std()), 3) if len(ivals) else '',
            'event_rms_db_mean': round(float(np.mean([r['rms_db'] for r in ev_rows])), 2),
            'event_centroid_mean_hz': round(float(np.mean([r['centroid_hz'] for r in ev_rows if r['centroid_hz'] != ''])), 1),
        })
    return summary, ev_rows

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('target', help='wavファイル、またはwavが入ったフォルダ')
    ap.add_argument('--out', default='chewing_results', help='出力フォルダ')
    args = ap.parse_args()
    t = Path(args.target)
    files = [t] if t.is_file() else sorted(t.glob('*.wav')) + sorted(t.glob('*.WAV'))
    if not files:
        print('wavファイルが見つかりません:', t); sys.exit(1)
    outdir = Path(args.out); outdir.mkdir(parents=True, exist_ok=True)
    summaries, all_events = [], []
    for f in files:
        s, evs = analyze(f)
        summaries.append(s); all_events.extend(evs)
        print(f"{f.name}: chews={s['n_chews']}, centroid={s['centroid_mean_hz']} Hz, rms={s['rms_dbfs']} dBFS")
    with open(outdir / 'summary.csv', 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=list(summaries[0].keys()))
        w.writeheader(); w.writerows(summaries)
    if all_events:
        with open(outdir / 'events.csv', 'w', newline='', encoding='utf-8') as fh:
            w = csv.DictWriter(fh, fieldnames=list(all_events[0].keys()))
            w.writeheader(); w.writerows(all_events)
    print('saved:', outdir / 'summary.csv', f'({len(summaries)} files, {len(all_events)} events)')

if __name__ == '__main__':
    main()
