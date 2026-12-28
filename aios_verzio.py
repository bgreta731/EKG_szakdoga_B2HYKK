import argparse
import csv
import glob
import hashlib
import json
import os
import platform
import re
import time
from collections import defaultdict
import numpy as np
from PIL import Image
from scipy.signal import find_peaks
from scipy.stats import binomtest
import matplotlib.pyplot as plt
SEED = 42
PRE_S, POST_S, BEAT_LEN = 0.25, 0.45, 64
ABLAK_S, LEPES_S = 3.0, 0.5       # 3 mp-es ablak, 0,5 mp-es lépés
MAGAS, SZELES = 64, 128           # csempe mérete (px)
PAD = 6                           # függőleges ráhagyás a görbe körül (px)
ID_MINTA = re.compile(r"patient(\d+)_", re.IGNORECASE)
HOSSZ_MINTA = re.compile(r"_(\d+(?:\.\d+)?)mp_teszt\.png$",re.IGNORECASE)

def kep_hossza_mp(path):
    nev = os.path.basename(path)
    talalat = HOSSZ_MINTA.search(nev)
    if not talalat:
        raise ValueError(f"A fájlnévből nem olvasható ki a felvétel hossza: {nev}")
    return float(talalat.group(1))
def _klaszterek(idx):
    if len(idx) == 0:
        return []
    out, s = [], idx[0]
    for a, b in zip(idx[:-1], idx[1:]):
        if b - a > 1:
            out.append((s, a))
            s = b
    out.append((s, idx[-1]))
    return out

def panel_kivagas(rgb, panel=2):
    fekete = rgb.max(axis=2) < 100
    sorok = _klaszterek(np.flatnonzero(fekete.mean(axis=1) > 0.6))
    if len(sorok) != 6:
        raise ValueError(f"{len(sorok)} vízszintes keret található 6 helyett (a kép nem a várt 3 paneles elrendezésű?)")
    r0 = sorok[2 * (panel - 1)][1] + 1
    r1 = sorok[2 * (panel - 1) + 1][0] - 1
    oszl = _klaszterek(np.flatnonzero(fekete[r0:r1 + 1].mean(axis=0) > 0.9))
    if len(oszl) < 2:
        raise ValueError("A panel függőleges keretei nem találhatók.")
    c0, c1 = oszl[0][1] + 1, oszl[-1][0] - 1
    return rgb[r0:r1 + 1, c0:c1 + 1]

def nyomvonal_suly(crop):
    r = crop[..., 0].astype(float)
    b = crop[..., 2].astype(float)
    return np.clip((b - r) / 204.0, 0, 1)
def jel_a_kepbol(w, kuszob=0.3):
    maszk = w > kuszob
    van = maszk.any(axis=0)
    xs = np.flatnonzero(van)
    if xs.size < 100:
        raise ValueError("Nem található kék görbe a panelben.")
    x0, x1 = xs[0], xs[-1]
    w, maszk, van = w[:, x0:x1 + 1], maszk[:, x0:x1 + 1], van[x0:x1 + 1]
    h, n = w.shape
    sor = np.arange(h)[:, None]
    top = np.argmax(maszk, axis=0).astype(float)
    bot = (h - 1 - np.argmax(maszk[::-1], axis=0)).astype(float)
    atl = (w * sor).sum(0) / np.maximum(w.sum(0), 1e-9)
    top[~van] = bot[~van] = atl[~van] = np.nan
    alap = np.nanmedian(atl)
    y = np.where(np.abs(top - alap) >= np.abs(bot - alap), top, bot)
    idx = np.arange(n)
    ok = ~np.isnan(y)
    y = np.interp(idx, idx[ok], y[ok])
    return -y, y, w

def feldolgoz(path, hossz_mp):
    rgb = np.asarray(Image.open(path).convert("RGB"))
    w = nyomvonal_suly(rgb)
    sig, y, w = jel_a_kepbol(w)
    return {"fajl": path, "sig": sig,"y": y, "w": w, "fs": (w.shape[1] - 1) / hossz_mp}

def sablon(d):
    sig = d["sig"] - np.median(d["sig"])
    fs = d["fs"]
    p1, p99 = np.percentile(sig, 1), np.percentile(sig, 99)
    if abs(p1) > abs(p99):
        sig, p1, p99 = -sig, -p99, -p1
    peaks, _ = find_peaks(sig, distance=max(1, int(0.3 * fs)), prominence=0.4 * (p99 - p1))
    a, b = int(PRE_S * fs), int(POST_S * fs)
    beats = []
    for p in peaks:
        if p - a < 0 or p + b >= len(sig):
            continue
        s = sig[p - a:p + b + 1]
        s = np.interp(np.linspace(0, len(s) - 1, BEAT_LEN), np.arange(len(s)), s)
        beats.append((s - s.mean()) / (s.std() + 1e-9))
    beats = np.array(beats)
    if len(beats) == 0:
        raise ValueError("Nem található R-csúcs.")
    if len(beats) >= 5:                      # kilógó verések eldobása
        med = np.median(beats, axis=0)
        c = np.array([np.corrcoef(x, med)[0, 1] for x in beats])
        if (c > 0.8).sum() >= 3:
            beats = beats[c > 0.8]
    tpl = beats.mean(axis=0)
    return beats, (tpl - tpl.mean()) / (tpl.std() + 1e-9)
def tpl_pontszamok(ref, tesztek):
    ref_tpl = np.array([sablon(d)[1] for d in ref])
    S = []
    for d in tesztek:
        beats, _ = sablon(d)
        S.append((beats @ ref_tpl.T / BEAT_LEN).mean(axis=0))
    return np.array(S)
def csempe(w, a, b, x, ab):
    t = np.clip(w[a:b + 1, x:x + ab], 0, 1)
    im = Image.fromarray((t * 255).astype(np.uint8)).resize((SZELES, MAGAS), Image.BILINEAR)
    v = np.asarray(im, dtype=np.float32)
    return v / (v.max() + 1e-6)
def y_tartomany(d):
    h = d["w"].shape[0]
    y0 = int(max(0, np.percentile(d["y"], 0.5) - PAD))
    y1 = int(min(h - 1, np.percentile(d["y"], 99.5) + PAD))
    return y0, y1
def teszt_csempek(d):
    y0, y1 = y_tartomany(d)
    ab, lepes = int(round(ABLAK_S * d["fs"])), int(round(LEPES_S * d["fs"]))
    W = d["w"].shape[1]
    return np.array([csempe(d["w"], y0, y1, x, ab) for x in range(0, W - ab + 1, lepes)],
                    dtype=np.float32)
def augmentalt_csempek(d, n, rng):
    w = d["w"]
    h, W = w.shape
    y0, y1 = y_tartomany(d)
    wp = np.pad(w, ((h, h), (0, 0)))
    ki = np.empty((n, MAGAS, SZELES), np.uint8)
    for i in range(n):
        ab = int(round(ABLAK_S * d["fs"] * rng.uniform(0.85, 1.15)))
        x = int(rng.integers(0, W - ab + 1))
        kozep = (y0 + y1) / 2 + rng.uniform(-0.05, 0.05) * (y1 - y0)
        fel = (y1 - y0) / 2 * rng.uniform(0.85, 1.15)
        a, b = int(round(kozep - fel)) + h, int(round(kozep + fel)) + h
        ki[i] = (csempe(wp, a, b, x, ab) * 255).astype(np.uint8)
    return ki

def cnn_pontszamok(ref, tesztek, args, naplo):
    import torch
    import torch.nn as nn
    torch.manual_seed(SEED)
    rng = np.random.default_rng(SEED)
    X = np.concatenate([augmentalt_csempek(d, args.aug, rng) for d in ref])
    Y = np.repeat(np.arange(len(ref)), args.aug)
    X = torch.from_numpy(X).float().div(255).unsqueeze(1)
    Y = torch.from_numpy(Y).long()
    def blk(i, o):
        return nn.Sequential(nn.Conv2d(i, o, 3, padding=1), nn.BatchNorm2d(o), nn.ReLU(), nn.MaxPool2d(2))
    model = nn.Sequential(blk(1, 16), blk(16, 32), blk(32, 64), blk(64, 64), nn.Flatten(),
                          nn.Dropout(0.4), nn.Linear(64 * (MAGAS // 16) * (SZELES // 16), 128),
                          nn.ReLU(), nn.Dropout(0.4), nn.Linear(128, len(ref)))
    opt = torch.optim.Adam(model.parameters(), 1e-3, weight_decay=1e-4)
    loss_fn = nn.CrossEntropyLoss(label_smoothing=0.1)
    tanulas = []
    for ep in range(args.epoch):
        model.train()
        perm = torch.randperm(len(X))
        tot = ok = 0
        for i in range(0, len(X), 128):
            idx = perm[i:i + 128]
            xb, yb = X[idx] + 0.03 * torch.randn(len(idx), 1, MAGAS, SZELES), Y[idx]
            opt.zero_grad()
            out = model(xb)
            loss = loss_fn(out, yb)
            loss.backward()
            opt.step()
            tot += loss.item() * len(idx)
            ok += (out.argmax(1) == yb).sum().item()
        tanulas.append({"epoch": ep + 1, "loss": tot / len(X), "tanito_pontossag": ok / len(X)})
        print(f"  epoch {ep + 1:02d}/{args.epoch}  loss={tot / len(X):.4f}  tanító pontosság={ok / len(X):.3f}")
    naplo["cnn_tanulas"] = tanulas
    model.eval()
    mappa = abra_mappa(args.out)
    cnn_referencia_abra(ref, mappa)
    cnn_szuro_abra(model, mappa)
    S = []
    with torch.no_grad():
        for d in tesztek:
            tiles = teszt_csempek(d)
            t = torch.from_numpy(tiles).unsqueeze(1)
            logits = model(t)
            log_probs = torch.log_softmax(logits, dim=1)
            S.append(log_probs.mean(0).numpy())
            pred_idx = int(log_probs.mean(0).argmax())
            pred_id = int(ref[pred_idx]["id"])
            tile_probs = torch.softmax(logits, dim=1)[:, pred_idx].numpy()
            cnn_idoablak_abra(d,  tile_probs,  pred_id,  d["id"],mappa)
    return np.array(S)

def embed_pontszamok(ref, tesztek):
    import torch
    import torchvision
    m = torchvision.models.resnet18(weights=torchvision.models.ResNet18_Weights.IMAGENET1K_V1)
    m.fc = torch.nn.Identity()
    m.eval()
    mean = torch.tensor([0.485, 0.456, 0.406]).view(1, 3, 1, 1)
    std = torch.tensor([0.229, 0.224, 0.225]).view(1, 3, 1, 1)
    def emb(d):
        t = 1 - torch.from_numpy(teszt_csempek(d)).unsqueeze(1).repeat(1, 3, 1, 1)  # sötét vonal fehér alapon
        t = torch.nn.functional.interpolate(t, size=(128, 256), mode="bilinear", align_corners=False)
        with torch.no_grad():
            e = m((t - mean) / std)
        e = torch.nn.functional.normalize(e, dim=1).mean(0)
        return torch.nn.functional.normalize(e, dim=0).numpy()
    R = np.array([emb(d) for d in ref])
    return np.array([R @ emb(d) for d in tesztek])
def wilson(k, n, z=1.96):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    dd = 1 + z * z / n
    c = (p + z * z / (2 * n)) / dd
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / dd
    return float(c - h), float(c + h)

def ertekel(nev, ref_ids, tesztek, S, ido_s, outdir, cmp_helyes=None):
    ids = np.array(ref_ids)
    rangok, sorok = [], []
    for i, d in enumerate(tesztek):
        sorrend = np.argsort(-S[i])
        rang = int(np.flatnonzero(ids[sorrend] == d["id"])[0]) + 1
        rangok.append(rang)
        sorok.append([os.path.basename(d["fajl"]), d["id"], *ids[sorrend[:3]], round(float(S[i][sorrend[0]]), 4), rang])
    rangok = np.array(rangok)
    n = len(rangok)
    m = {"modell": nev, "n_teszt": n, "ido_s": round(ido_s, 2)}
    for k in (1, 3, 5):
        db = int((rangok <= k).sum())
        lo, hi = wilson(db, n)
        m[f"top{k}"] = db / n if n else float("nan")
        m[f"top{k}_ci95"] = [round(lo, 4), round(hi, 4)]
    with open(os.path.join(outdir, f"{nev}_eredmeny.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["teszt_fajl", "valos_id", "tipp_1", "tipp_2", "tipp_3", "pontszam_1", "rang"])
        w.writerows(sorok)
    kmx = {i: j for j, i in enumerate(ref_ids)}
    K = np.zeros((len(ref_ids), len(ref_ids)), int)
    for s in sorok:
        K[kmx[s[1]], kmx[s[2]]] += 1
    with open(os.path.join(outdir, f"{nev}_konfuzio.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["valos\\tipp"] + list(ref_ids))
        for i, r in enumerate(K):
            w.writerow([ref_ids[i]] + list(r))
    fig, ax = plt.subplots(figsize=(16, 14))
    im = ax.imshow(K, cmap="Blues", interpolation="nearest")
    ax.set_title(f"{nev.upper()} – konfúziós mátrix")
    ax.set_xlabel("Felismert páciens")
    ax.set_ylabel("Valós páciens")
    ax.set_xticks(np.arange(len(ref_ids)))
    ax.set_yticks(np.arange(len(ref_ids)))
    ax.set_xticklabels(ref_ids, rotation=90, fontsize=7)
    ax.set_yticklabels(ref_ids, fontsize=7)
    fig.colorbar(im, ax=ax, label="Tesztfelvételek száma")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "abrak", f"{nev}_konfuzios_matrix.png"), dpi=180)
    plt.close(fig)
    rendezett_pontok = np.sort(S, axis=1)
    kulonbseg = rendezett_pontok[:, -1] - rendezett_pontok[:, -2]
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.hist(kulonbseg, bins=15, edgecolor="black", alpha=0.8)
    ax.set_title(f"{nev.upper()} – első és második jelölt pontszámkülönbsége")
    ax.set_xlabel("Első pontszám - második pontszám")
    ax.set_ylabel("Tesztfelvételek száma")
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "abrak", f"{nev}_pontszamkulonbseg.png"), dpi=180)
    plt.close(fig)
    print(f"\n[{nev}] top-1: {m['top1']*100:.1f}% (95% CI {m['top1_ci95']})  "
          f"top-3: {m['top3']*100:.1f}%  top-5: {m['top5']*100:.1f}%  "
          f"({n} teszt-kép, {ido_s:.1f} s)")
    if cmp_helyes is not None:               # páros összehasonlítás (McNemar, egzakt)
        ai = {os.path.basename(d["fajl"]): rangok[i] == 1 for i, d in enumerate(tesztek)}
        kozos = [f for f in ai if f in cmp_helyes]
        b = sum(ai[f] and not cmp_helyes[f] for f in kozos)
        c = sum((not ai[f]) and cmp_helyes[f] for f in kozos)
        p = binomtest(min(b, c), b + c, 0.5).pvalue if b + c else 1.0
        m["mcnemar"] = {"kozos_fajlok": len(kozos), "csak_ez_helyes": b, "csak_matek_helyes": c, "p": round(p, 4)}
        print(f"  McNemar a matematikai modellel: közös={len(kozos)}, csak ez helyes={b}, "
              f"csak a matek helyes={c}, p={p:.4f}")
    return m

def abra_mappa(outdir):
    mappa = os.path.join(outdir, "abrak")
    os.makedirs(mappa, exist_ok=True)
    return mappa

def tpl_referencia_abra(ref, mappa):
    n = len(ref)
    oszlopok = 7
    sorok = int(np.ceil(n / oszlopok))
    fig, axes = plt.subplots(sorok, oszlopok,  figsize=(20, 2.5 * sorok),   squeeze=False)
    ido = np.linspace(-PRE_S, POST_S, BEAT_LEN)
    for i, d in enumerate(ref):
        ax = axes.flat[i]
        beats, tpl = sablon(d)
        for beat in beats:
            ax.plot(ido, beat, color="steelblue", alpha=0.12, linewidth=0.6)
        ax.plot(ido, tpl, color="darkred", linewidth=1.8)
        ax.set_title(f"Páciens {d['id']}", fontsize=9)
        ax.grid(alpha=0.2)
    for i in range(n, sorok * oszlopok):
        axes.flat[i].axis("off")
    fig.suptitle( "TPL – referencia-ütésminták és átlagos sablonok", fontsize=15)
    fig.tight_layout()
    fig.savefig( os.path.join(mappa, "tpl_referencia_mintak.png"), dpi=180)
    plt.close(fig)

def tpl_osszehasonlitas(ref, tesztek, S, mappa, darab=6):
    ref_map = {d["id"]: d for d in ref}
    rang = np.argsort(-S, axis=1)
    helyes = []
    hibas = []
    for i, d in enumerate(tesztek):
        talalat = ref[0]["id"]  # csak inicializálás
        talalat = int(ref[rang[i, 0]]["id"])
        if talalat == d["id"]:
            helyes.append(i)
        else:
            hibas.append(i)
    valasztott = helyes[:darab] + hibas[:darab]
    for idx in valasztott:
        d = tesztek[idx]
        pred = int(ref[rang[idx, 0]]["id"])
        referencia = ref_map[d["id"]]
        ref_beats, ref_tpl = sablon(referencia)
        teszt_beats, teszt_tpl = sablon(d)
        ido = np.linspace(-PRE_S, POST_S, BEAT_LEN)
        fig, ax = plt.subplots(figsize=(10, 5))
        for beat in ref_beats:
            ax.plot(ido, beat, color="steelblue", alpha=0.12)
        for beat in teszt_beats:
            ax.plot(ido, beat, color="darkorange", alpha=0.12)
        ax.plot( ido, ref_tpl, color="blue", linewidth=2.5, label=f"Referencia: {d['id']}")
        ax.plot(ido, teszt_tpl,  color="darkorange", linewidth=2.5, label=f"Teszt: {d['id']}")
        all_corr = float(np.mean(teszt_beats @ ref_tpl / BEAT_LEN))
        ax.set_title(f"Valós páciens: {d['id']} | Felismert: {pred} | Korreláció: {all_corr:.3f}")
        ax.set_xlabel("Idő az R-csúcshoz képest (s)")
        ax.set_ylabel("Normalizált amplitúdó")
        ax.grid(alpha=0.3)
        ax.legend()
        fig.tight_layout()
        tipus = "helyes" if pred == d["id"] else "hibas"
        nev = os.path.basename(d["fajl"]).replace(".png", "")
        fig.savefig(os.path.join(mappa, f"tpl_{tipus}_{nev}.png"),dpi=180)
        plt.close(fig)

def cnn_referencia_abra(ref, mappa):
    n = len(ref)
    oszlopok = 7
    sorok = int(np.ceil(n / oszlopok))
    fig, axes = plt.subplots(sorok, oszlopok, figsize=(20, 2.8 * sorok),  squeeze=False)
    for i, d in enumerate(ref):
        ax = axes.flat[i]
        tiles = teszt_csempek(d)
        if len(tiles):
            minta = np.median(tiles, axis=0)
            ax.imshow(minta, cmap="gray", aspect="auto")
        ax.set_title(f"Páciens {d['id']}", fontsize=9)
        ax.axis("off")
    for i in range(n, sorok * oszlopok):
        axes.flat[i].axis("off")
    fig.suptitle("CNN – referenciafelvételekből származó reprezentatív képcsempék",  fontsize=15)
    fig.tight_layout()
    fig.savefig( os.path.join(mappa, "cnn_referencia_csempek.png"),  dpi=180)
    plt.close(fig)

def cnn_szuro_abra(model, mappa):
    szurok = model[0][0].weight.detach().cpu().numpy()
    n = len(szurok)
    oszlopok = 4
    sorok = int(np.ceil(n / oszlopok))
    fig, axes = plt.subplots( sorok, oszlopok, figsize=(10, 2.5 * sorok),  squeeze=False)
    for i, ax in enumerate(axes.flat):
        if i >= n:
            ax.axis("off")
            continue
        kep = szurok[i, 0]
        ax.imshow(kep, cmap="seismic")
        ax.set_title(f"Szűrő {i + 1}")
        ax.axis("off")
    fig.suptitle("CNN – az első konvolúciós réteg megtanult szűrői", fontsize=14)
    fig.tight_layout()
    fig.savefig(os.path.join(mappa, "cnn_tanult_szurok.png"), dpi=180)
    plt.close(fig)

def cnn_idoablak_abra(d, tile_probs, pred_id, true_id, mappa):
    fs = d["fs"]
    ab = int(round(ABLAK_S * fs))
    lepes = int(round(LEPES_S * fs))
    idopontok = (np.arange(len(tile_probs)) * lepes + ab / 2) / fs
    ido = np.arange(len(d["sig"])) / fs
    fig, axes = plt.subplots(2, 1, figsize=(13, 7), sharex=True,  gridspec_kw={"height_ratios": [2, 1]})
    jel = d["sig"]
    jel = (jel - np.mean(jel)) / (np.std(jel) + 1e-9)
    axes[0].plot(ido, jel, linewidth=0.7)
    axes[0].set_ylabel("Normalizált jel")
    axes[0].set_title(f"CNN időablakos pontszámok | Valós páciens: {true_id} | Felismert páciens: {pred_id}")
    axes[0].grid(alpha=0.3)
    axes[1].plot(idopontok, tile_probs,  marker="o",  markersize=3, linewidth=1)
    axes[1].set_xlabel("Idő (s)")
    axes[1].set_ylabel("Osztálypontszám")
    axes[1].set_ylim(0, 1)
    axes[1].grid(alpha=0.3)
    fig.tight_layout()
    nev = os.path.basename(d["fajl"]).replace(".png", "")
    fig.savefig(os.path.join(mappa, f"cnn_idoablak_{nev}.png"),  dpi=180)
    plt.close(fig)

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()
def fajlok(mappa):
    ki = defaultdict(list)
    for p in sorted(glob.glob(os.path.join(mappa, "*.png"))):
        mo = ID_MINTA.search(os.path.basename(p))
        if mo:
            ki[int(mo.group(1))].append(p)
    return ki

def cmp_beolvas(path, oszlop_fajl, oszlop_tipp):
    ki = {}
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            ki[os.path.basename(r[oszlop_fajl])] = r[oszlop_tipp]
    return ki
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref-dir", required=True)
    ap.add_argument("--test-dir", default=None, help="ha üres: a --ref-dir többi képe a teszt")
    ap.add_argument("--modell", default="mind", choices=["tpl", "cnn", "embed", "mind"])
    ap.add_argument("--hossz-mp", type=float, default=60.0)
    ap.add_argument("--epoch", type=int, default=15)
    ap.add_argument("--aug", type=int, default=200, help="augmentált csempe / páciens")
    ap.add_argument("--out", default="eredmenyek_ai")
    ap.add_argument("--cmp-csv", help="a matematikai modell eredménye (páros összehasonlításhoz)")
    ap.add_argument("--cmp-fajl-oszlop", default="teszt_fajl")
    ap.add_argument("--cmp-id-oszlop", default="tipp_1")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    mappa = abra_mappa(args.out)
    rf = fajlok(args.ref_dir)
    ref_ut = {i: v[0] for i, v in rf.items()}
    if args.test_dir:
        tf = fajlok(args.test_dir)
        teszt_ut = [(i, p) for i, v in tf.items() if i in ref_ut for p in v]
    else:
        teszt_ut = [(i, p) for i, v in rf.items() for p in v[1:]]
    ref_ids_int = sorted(ref_ut)
    print(f"{len(ref_ids_int)} referencia-páciens, {len(teszt_ut)} teszt-kép.")
    naplo = {"parameterek": vars(args), "seed": SEED,
             "verziok": {"python": platform.python_version(), "numpy": np.__version__}, "hibak": []}
    ref, tesztek = [], []
    for i in ref_ids_int:
        d = feldolgoz(ref_ut[i], args.hossz_mp)
        d["id"] = i
        ref.append(d)
    for i, p in teszt_ut:
        try:
            hossz_mp = kep_hossza_mp(p)
            d = feldolgoz(p, hossz_mp)
            d["id"] = i
            tesztek.append(d)
        except Exception as e:
            naplo["hibak"].append(f"{os.path.basename(p)}: {e}")
            print(f"[HIBA] {os.path.basename(p)}: {e}")
    naplo["referencia_fajlok"] = {str(i): {"fajl": os.path.basename(ref_ut[i]), "sha256": sha256(ref_ut[i])}
                                  for i in ref_ids_int}
    naplo["teszt_fajlok"] = {os.path.basename(d["fajl"]): sha256(d["fajl"]) for d in tesztek}
    ref_ids = ref_ids_int
    cmp_helyes = None
    if args.cmp_csv:
        tipp = cmp_beolvas(args.cmp_csv, args.cmp_fajl_oszlop, args.cmp_id_oszlop)
        valos = {os.path.basename(d["fajl"]): d["id"] for d in tesztek}
        cmp_helyes = {f: int(re.findall(r"\d+", t)[0]) == valos[f] for f, t in tipp.items() if f in valos}
    modellek = ["tpl", "cnn", "embed"] if args.modell == "mind" else [args.modell]
    naplo["eredmenyek"] = []
    for nev in modellek:
        t0 = time.time()
        if nev == "tpl":
            S = tpl_pontszamok(ref, tesztek)
            print("\nTPL referencia-ütésminták ábrázolása...")
            tpl_referencia_abra(ref, mappa)
            print("TPL helyes és hibás felismerések ábrázolása...")
            tpl_osszehasonlitas(ref, tesztek, S, mappa)
        elif nev == "cnn":
            import torch
            naplo["verziok"]["torch"] = torch.__version__
            print("\nCNN tanítása a referencia-képeken...")
            S = cnn_pontszamok(ref, tesztek, args, naplo)
        else:
            import torchvision
            naplo["verziok"]["torchvision"] = torchvision.__version__
            S = embed_pontszamok(ref, tesztek)
        naplo["eredmenyek"].append(ertekel(nev, ref_ids, tesztek, S, time.time() - t0, args.out, cmp_helyes))
    with open(os.path.join(args.out, "futas_naplo.json"), "w", encoding="utf-8") as f:
        json.dump(naplo, f, ensure_ascii=False, indent=2)
    print(f"\nEredmények és napló: {args.out}/")

if __name__ == "__main__":
    main()