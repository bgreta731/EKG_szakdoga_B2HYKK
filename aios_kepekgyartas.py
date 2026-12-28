from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import wfdb
from scipy.signal import butter, sosfiltfilt
from fuggvenyek import ekg_szamsor
from hankel_OWN import ptb_rekordok
PACIENSLISTA = [104, 105, 116, 117, 121, 122, 131, 150, 155, 156, 165, 166, 169, 170, 172, 173, 174, 180,
                               182, 184, 185, 198, 214, 229, 233, 234, 235, 236, 237, 238, 239, 240, 241, 242, 243, 244,
                               245, 246, 247, 248, 249, 251, 252]
VEZETES = "ii"
PTB_ADATBAZIS = "ptbdb/1.0.0"
REFERENCIA_HOSSZ_MP = 60.0
TESZT_MAX_HOSSZ_MP = 60.0
TESZT_MIN_HOSSZ_MP = 50.0
ALSO_HATAR_HZ = 0.5
FELSO_HATAR_HZ = 40.0
SZURO_REND = 4
KIMENETI_MAPPA = Path("AI_teszt")
VEZETES_INDEX = {
    "i": 0, "ii": 1, "iii": 2,
    "1": 0, "2": 1, "3": 2,
    "avr": 3, "avl": 4, "avf": 5,
    "v1": 6, "v2": 7, "v3": 8,
    "v4": 9, "v5": 10, "v6": 11,
    "vx": 12, "vy": 13, "vz": 14}

def jel_szurese(nyers_jel, fs):
    sos = butter(SZURO_REND, [ALSO_HATAR_HZ, FELSO_HATAR_HZ], btype="bandpass", fs=fs, output="sos")
    return sosfiltfilt(sos, nyers_jel)

def abra_mentese(szurt_jel, fs, paciens_id, rekord_nev):
    KIMENETI_MAPPA.mkdir(parents=True, exist_ok=True)
    ido = np.arange(len(szurt_jel)) / fs
    tenyleges_hossz = len(szurt_jel) / fs
    fig, ax = plt.subplots(figsize=(18, 4))
    ax.plot(ido, szurt_jel, color="#0066cc", linewidth=0.8)
    ax.set_title(f"EKG – páciens {paciens_id:03d} – {rekord_nev}")
    ax.set_xlabel("Idő (s)")
    ax.set_ylabel("Amplitúdó")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fajlnev = (f"patient{paciens_id:03d}_{Path(rekord_nev).name}_{tenyleges_hossz:.2f}mp_teszt.png")
    kimenet = KIMENETI_MAPPA / fajlnev
    fig.savefig(kimenet, dpi=180, bbox_inches="tight")
    plt.close(fig)
    return kimenet

def teljes_rekord_betoltese(paciens_id, rekord_nev):
    paciens_str = str(paciens_id).zfill(3)
    online_dir = f"{PTB_ADATBAZIS}/patient{paciens_str}"
    return wfdb.rdrecord(record_name=rekord_nev,  pn_dir=online_dir)

def jel_betoltese(paciens_id, rekord_nev, kezdo_mp, hossz_mp):
    for probalkozas in range(3):
        jel, fs = ekg_szamsor(paciens_id, rekord_nev, vezetes=VEZETES, kezdo_mp=kezdo_mp, hossz_mp=hossz_mp)
        if jel is not None and fs is not None:
            jel = np.asarray(jel, dtype=float)
            if (
                jel.ndim == 1
                and len(jel) > 0
                and np.all(np.isfinite(jel))):
                return jel, fs
        if probalkozas < 2:
            print(f"    Újrapróbálkozás ({probalkozas + 1}/2)...")
    return None, None

def referencia_rekord_keresese(paciens_id, rekordlista):
    for rekord_nev in rekordlista:
        jel, fs = jel_betoltese( paciens_id, rekord_nev, kezdo_mp=0, hossz_mp=REFERENCIA_HOSSZ_MP)
        if jel is None:
            continue
        if len(jel) / fs >= REFERENCIA_HOSSZ_MP:
            return rekord_nev
    return None

def paciens_tesztkepeinek_mentese(paciens_id):
    rekordlista = ptb_rekordok(paciens_id)
    if not rekordlista:
        return 0, ["Nem található felvétel."]
    hibak = []
    referencia_rekord = referencia_rekord_keresese(paciens_id, rekordlista)
    if referencia_rekord is None:
        return 0, ["Nem található megfelelő referenciaként használható felvétel."]
    if len(rekordlista) > 1:
        mentett_kepek = 0
        for rekord_nev in rekordlista:
            if rekord_nev == referencia_rekord:
                continue
            try:
                jel, fs = jel_betoltese(paciens_id, rekord_nev, kezdo_mp=0,  hossz_mp=TESZT_MAX_HOSSZ_MP)
                if jel is None:
                    hibak.append(f"{rekord_nev}: nem sikerült betölteni.")
                    continue
                tenyleges_hossz = len(jel) / fs
                if tenyleges_hossz < TESZT_MAX_HOSSZ_MP:
                    hibak.append(f"{rekord_nev}: csak {tenyleges_hossz:.2f} mp, ezért kihagyva." )
                    continue
                szurt_jel = jel_szurese(jel, fs)
                abra_mentese(szurt_jel, fs, paciens_id, rekord_nev)
                mentett_kepek += 1
            except Exception as e:
                hibak.append(f"{rekord_nev}: {e}")
        return mentett_kepek, hibak

    try:
        rekord = teljes_rekord_betoltese(paciens_id, referencia_rekord)
        fs = rekord.fs
        teljes_hossz_mp = rekord.sig_len / fs
        teszt_hossz_mp = min( TESZT_MAX_HOSSZ_MP, teljes_hossz_mp - REFERENCIA_HOSSZ_MP)
        if teszt_hossz_mp < TESZT_MIN_HOSSZ_MP:
            hibak.append( f"A felvétel {teljes_hossz_mp:.2f} mp hosszú. Legalább {REFERENCIA_HOSSZ_MP + TESZT_MIN_HOSSZ_MP:.0f} mp "
                "szükséges.")
            return 0, hibak
        kezdo_minta = rekord.sig_len - int(round(teszt_hossz_mp * fs))
        veg_minta = rekord.sig_len
        vezetes_idx = VEZETES_INDEX[VEZETES.lower()]
        jel = rekord.p_signal[kezdo_minta:veg_minta,vezetes_idx]
        jel = np.nan_to_num(jel)
        tenyleges_hossz = len(jel) / fs
        if tenyleges_hossz < TESZT_MIN_HOSSZ_MP:
            hibak.append(f"A tényleges tesztszakasz csak {tenyleges_hossz:.2f} mp.")
            return 0, hibak
        szurt_jel = jel_szurese(jel, fs)
        abra_mentese( szurt_jel,fs, paciens_id, referencia_rekord)
        return 1, hibak
    except Exception as e:
        hibak.append(f"Az egyetlen felvétel feldolgozása sikertelen: {e}")
        return 0, hibak
def main():
    KIMENETI_MAPPA.mkdir(parents=True, exist_ok=True)
    osszes_kep = 0
    sikeres_paciensek = 0
    print("=" * 65)
    print("EKG TESZTKÉPEK ELKÉSZÍTÉSE")
    print("=" * 65)
    print(f"Elvezetés: {VEZETES}")
    print(f"Kimeneti mappa: {KIMENETI_MAPPA.resolve()}")
    print(f"Páciensek száma: {len(PACIENSLISTA)}")
    print()
    for paciens_id in PACIENSLISTA:
        print(f"Páciens {paciens_id:03d} feldolgozása...")
        darab, hibak = paciens_tesztkepeinek_mentese( paciens_id)
        osszes_kep += darab
        if darab > 0:
            sikeres_paciensek += 1
            print(f"  Elkészült képek: {darab}")
        else:
            print("  Nem készült tesztkép.")
        for hiba in hibak:
            print(f"  FIGYELEM: {hiba}")
    print()
    print("=" * 65)
    print("FELDOLGOZÁS BEFEJEZVE")
    print("=" * 65)
    print(f"Tesztképpel rendelkező páciensek: {sikeres_paciensek}")
    print(f"Elkészült tesztképek száma: {osszes_kep}")
    print(f"Mentési hely: {KIMENETI_MAPPA.resolve()}")
if __name__ == "__main__":
    main()
