from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import wfdb
from wfdb import processing
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.signal import butter, sosfiltfilt
from fuggvenyek import ekg_szamsor
from fuggvenyek import ekg_szamsor
from hankel_OWN import (ptb_rekordok, butterworth_szures, r_csucsok_keresese, szivveresek_dinamikus_kivagasa)

PTB_ADATBAZIS = "ptbdb/1.0.0"
PACIENSLISTA = (104, 105, 116, 117, 121, 122, 131, 150, 155, 156, 165, 166, 169, 170, 172, 173, 174, 180,
                               182, 184, 185, 198, 214, 229, 233, 234, 235, 236, 237, 238, 239, 240, 241, 242, 243, 244,
                               245, 246, 247, 248, 249, 251, 252, 255, 260, 263, 264, 266, 267, 277, 279, 284)
VEZETES = "ii"
KEZDO_MP = 0.0
HOSSZ_MP = 60.0
ALSO_HATAR_HZ = 0.5
FELSO_HATAR_HZ = 40.0
JOBB_ARANY = 0.60
SZURO_REND = 4
EREDMENYMAPPA = Path("AI_referencia")

def abra_mentese(nyers_jel: np.ndarray, szurt_jel: np.ndarray, r_csucsok: np.ndarray,
    szivveresek: list[dict], fs: float, paciens_id: int, rekord_nev: str,
    detektalasi_hiba: str | None = None,) -> Path:
    nyers_jel = np.asarray(nyers_jel, dtype=float)
    szurt_jel = np.asarray(szurt_jel, dtype=float)
    r_csucsok = np.asarray(r_csucsok, dtype=int)
    ido = np.arange(nyers_jel.size) / fs
    tenyleges_hossz_mp = nyers_jel.size / fs
    abra, tengelyek = plt.subplots(3, 1, figsize=(18, 12), sharex=True)
    tengelyek[0].plot(ido, nyers_jel, color="#555555", linewidth=0.65)
    tengelyek[0].set_title("Szűrés előtt – nyers II-es elvezetés")
    tengelyek[0].set_ylabel("Amplitúdó [mV]")
    tengelyek[0].grid(alpha=0.2)
    tengelyek[1].plot(ido, szurt_jel, color="#0066cc", linewidth=0.65)
    tengelyek[1].set_title("Szűrés után – 0,5–40 Hz Butterworth")
    tengelyek[1].set_ylabel("Amplitúdó [mV]")
    tengelyek[1].grid(alpha=0.2)
    kozos_also = min(float(np.min(nyers_jel)), float(np.min(szurt_jel)))
    kozos_felso = max(float(np.max(nyers_jel)), float(np.max(szurt_jel)))
    kozos_tartomany = kozos_felso - kozos_also
    if kozos_tartomany == 0:
        kozos_tartomany = 1.0
    kozos_margo = 0.05 * kozos_tartomany
    tengelyek[0].set_ylim(kozos_also - kozos_margo, kozos_felso + kozos_margo)
    tengelyek[1].set_ylim(kozos_also - kozos_margo, kozos_felso + kozos_margo)
    tengelyek[2].plot(ido, szurt_jel, color="#0066cc", linewidth=0.75, zorder=2)
    szurt_also = float(np.min(szurt_jel))
    szurt_felso = float(np.max(szurt_jel))
    szurt_tartomany = szurt_felso - szurt_also
    if szurt_tartomany == 0:
        szurt_tartomany = 1.0
    y_margo = 0.08 * szurt_tartomany
    also_y = szurt_also - y_margo
    felso_y = szurt_felso + y_margo
    for szivveres in szivveresek:
        kezdet_mp = szivveres["kezdet"] / fs
        veg_mp = szivveres["veg"] / fs
        tegla = plt.Rectangle(
            (kezdet_mp, also_y),
            veg_mp - kezdet_mp,
            felso_y - also_y,
            facecolor="none",
            edgecolor="#138a36",
            linewidth=1.0,
            alpha=0.9,
            zorder=3,)
        tengelyek[2].add_patch(tegla)
    if r_csucsok.size > 0:
        ervenyes_r_csucsok = r_csucsok[
            (r_csucsok >= 0) & (r_csucsok < szurt_jel.size)]
        r_idopontok = ervenyes_r_csucsok / fs
        r_amplitudok = szurt_jel[ervenyes_r_csucsok]
        tengelyek[2].scatter(
            r_idopontok, r_amplitudok,
            color="#ffb000", edgecolor="#a86600",
            linewidth=0.7, s=34, zorder=4,)
    tengelyek[2].set_title("Dinamikus szívverésablakok és felismert R-csúcsok")
    tengelyek[2].set_xlabel("Idő [s]")
    tengelyek[2].set_ylabel("Amplitúdó [mV]")
    tengelyek[2].set_ylim(also_y, felso_y)
    tengelyek[2].grid(alpha=0.2)
    jelmagyarazat = [
        Patch(
            facecolor="none", edgecolor="#138a36",
            linewidth=1.0, label="Dinamikus szívverésablak"),
        Line2D(
            [0], [0], marker="o", color="none",
            markerfacecolor="#ffb000", markeredgecolor="#a86600",
            markersize=7, label="Felismert R-csúcs"),]
    tengelyek[2].legend(handles=jelmagyarazat, loc="upper right")
    if detektalasi_hiba is not None:
        tengelyek[2].text(
            0.01, 0.97,
            f"Az R-csúcs-detektálás sikertelen:\n{detektalasi_hiba}",
            transform=tengelyek[2].transAxes,
            horizontalalignment="left",
            verticalalignment="top",
            color="#aa0000",
            fontsize=9,
            bbox={
                "facecolor": "white",
                "edgecolor": "#aa0000",
                "alpha": 0.9,
                "boxstyle": "round,pad=0.4",},)
    abra.suptitle(
        f"PTB patient{paciens_id:03d} / {rekord_nev} – "
        f"II-es elvezetés, első {tenyleges_hossz_mp:.1f} másodperc\n"
        f"Felismert R-csúcsok: {r_csucsok.size}, "
        f"teljes dinamikus ablakok: {len(szivveresek)}",
        fontsize=14,)
    abra.tight_layout()
    EREDMENYMAPPA.mkdir(parents=True, exist_ok=True)
    fajl = EREDMENYMAPPA / (
        f"patient{paciens_id:03d}_{rekord_nev}_ii_elso60mp.png")
    abra.savefig(fajl, dpi=180, bbox_inches="tight")
    plt.close(abra)
    return fajl

def paciens_minden_felvetelenek_feldolgozasa(paciens_id: int,) -> tuple[int, list[str]]:
    rekordlista = ptb_rekordok(paciens_id)
    if not rekordlista:
        raise ValueError("A pácienshez nem található PTB-rekord.")
    sikeres_felvetelek = 0
    hibak: list[str] = []
    print(f"\n[PÁCIENS] patient{paciens_id:03d}, rekordok száma: {len(rekordlista)}")
    for rekord_nev in rekordlista:
        try:
            nyers_jel, fs = ekg_szamsor(
                sorszam=paciens_id,
                rekord_nev=rekord_nev,
                vezetes=VEZETES,
                kezdo_mp=KEZDO_MP,
                hossz_mp=HOSSZ_MP,)
            if nyers_jel is None or fs is None:
                raise RuntimeError("Az ekg_szamsor() nem tudta betölteni a jelet.")
            fs = float(fs)
            nyers_jel = np.asarray(nyers_jel, dtype=float)
            if nyers_jel.ndim != 1:
                raise ValueError("A betöltött EKG-jel nem egydimenziós.")
            if nyers_jel.size == 0:
                raise ValueError("A betöltött EKG-jel üres.")
            if not np.all(np.isfinite(nyers_jel)):
                raise ValueError("A betöltött EKG-jel NaN vagy végtelen értéket tartalmaz.")
            tenyleges_hossz_mp = nyers_jel.size / fs
            if tenyleges_hossz_mp < HOSSZ_MP:
                print(
                    f"  [FIGYELEM] {rekord_nev}: csak "
                    f"{tenyleges_hossz_mp:.1f} másodperc áll rendelkezésre.")
            szurt_jel = butterworth_szures(nyers_jel, fs)
            r_csucsok = np.asarray([], dtype=int)
            szivveresek: list[dict] = []
            detektalasi_hiba = None
            try:
                r_csucsok = r_csucsok_keresese(szurt_jel, fs)
                szivveresek = szivveresek_dinamikus_kivagasa(
                    jel=szurt_jel,
                    r_csucsok=r_csucsok,
                    fs=fs,
                    jobb_arany=JOBB_ARANY,)
            except Exception as hiba:
                detektalasi_hiba = str(hiba)
                print(
                    f"  [FIGYELEM] {rekord_nev}: az R-csúcsok vagy "
                    f"szívverésablakok nem készültek el: {hiba}")
            fajl = abra_mentese(
                nyers_jel=nyers_jel,
                szurt_jel=szurt_jel,
                r_csucsok=r_csucsok,
                szivveresek=szivveresek,
                fs=fs,
                paciens_id=paciens_id,
                rekord_nev=rekord_nev,
                detektalasi_hiba=detektalasi_hiba,)
            sikeres_felvetelek += 1
            print(
                f"  [KÉSZ] {rekord_nev}: hossz={tenyleges_hossz_mp:.1f} s, "
                f"R-csúcsok={r_csucsok.size}, ablakok={len(szivveresek)} "
                f"-> {fajl}")
        except Exception as hiba:
            uzenet = f"patient{paciens_id:03d} / {rekord_nev}: {hiba}"
            hibak.append(uzenet)
            print(f"  [HIBA] {uzenet}")
    return sikeres_felvetelek, hibak

def main() -> None:
    print(
        f"Minden páciens minden felvételének feldolgozása\n"
        f"Elvezetés: {VEZETES}, kért hossz: {HOSSZ_MP:.0f} másodperc")
    osszes_rekord = 0
    sikeres_rekordok = 0
    osszes_hiba: list[str] = []
    for paciens_id in PACIENSLISTA:
        try:
            rekordok_szama = len(ptb_rekordok(paciens_id))
            osszes_rekord += rekordok_szama
            sikeres, hibak = paciens_minden_felvetelenek_feldolgozasa(
                paciens_id=paciens_id,)
            sikeres_rekordok += sikeres
            osszes_hiba.extend(hibak)
        except Exception as hiba:
            uzenet = f"patient{paciens_id:03d}: {hiba}"
            osszes_hiba.append(uzenet)
            print(f"[HIBA] {uzenet}")
    print("\n" + "=" * 70)
    print(f"Összes megtalált rekord: {osszes_rekord}")
    print(f"Elmentett ábrák: {sikeres_rekordok}")
    print(f"Sikertelen rekordok: {len(osszes_hiba)}")
    print(f"Eredménymappa: {EREDMENYMAPPA}")
    if osszes_hiba:
        print("\nSikertelen esetek:")
        for hiba in osszes_hiba:
            print(f"  - {hiba}")

if __name__ == "__main__":
    main()


