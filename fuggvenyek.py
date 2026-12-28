import wfdb
import matplotlib.pyplot as plt
import numpy as np
import urllib.request
import re

#1. a paciens adatainak megjelenítése a tartalmat hordozó esetekben
def paciens_adatok(sorszam):
    paciens_str = str(sorszam).zfill(3)
    patient_folder = f"patient{paciens_str}"
    base_dir = 'ptbdb/1.0.0'
    full_path = f"{base_dir}/{patient_folder}"
    print(f"--- PTB: {paciens_str}. páciens adatainak keresése... ---\n")

    try:
        url = f"https://physionet.org/files/{full_path}/"
        with urllib.request.urlopen(url) as response:
            html = response.read().decode('utf-8')

        rekord_lista = sorted(list(set(re.findall(r'href="(s\d{4}[a-zA-Z_]*)\.hea"', html))))
        if not rekord_lista:
            return f"Nincs rekord itt: {url}"
        talalt_db = 0
        for nev in rekord_lista:
            try:
                header = wfdb.rdheader(record_name=nev, pn_dir=full_path)
                talalt_db += 1
                print(f"{talalt_db} Talált fájl: {nev}")
                for line in header.comments:
                    nev_resz = line.split(':')[0].strip()
                    ertek = line.split(':')[1].strip()
                    if ertek != 'n/a' and ertek != 'unknown':
                        print(nev_resz, ':', ertek)
                print("-" * 40)
            except Exception as e:
                continue
        return f"\nÖsszesen {talalt_db} felvétel"
    except Exception as e:
        return f"Hiba: {e}"


#2. a felvétel mentése képként
def paciens_ekg_kep(sorszam, masodperc):
    paciens_str = str(sorszam).zfill(3)
    full_online_dir = 'ptbdb/1.0.0/patient' + paciens_str
    vezetes_bevitel = input('Vezetések: ')
    keresett_vezetesek = [v.strip().lower() for v in vezetes_bevitel.split(',') if v.strip()]

    ptb_sorrend = {'1': {'idx': 0, 'nev': 'i'}, '2': {'idx': 1, 'nev': 'ii'}, '3': {'idx': 2, 'nev': 'iii'},
                   'avr': {'idx': 3, 'nev': 'avr'}, 'avl': {'idx': 4, 'nev': 'avl'}, 'avf': {'idx': 5, 'nev': 'avf'},
                   'v1': {'idx': 6, 'nev': 'v1'}, 'v2': {'idx': 7, 'nev': 'v2'}, 'v3': {'idx': 8, 'nev': 'v3'},
                   'v4': {'idx': 9, 'nev': 'v4'}, 'v5': {'idx': 10, 'nev': 'v5'}, 'v6': {'idx': 11, 'nev': 'v6'},
                   'vx': {'idx': 12, 'nev': 'vx'}, 'vy': {'idx': 13, 'nev': 'vy'}, 'vz': {'idx': 14, 'nev': 'vz'}}
    try:
        url = f"https://physionet.org/files/{full_online_dir}/"
        with urllib.request.urlopen(url) as response:
            html = response.read().decode('utf-8')
        records = sorted(list(set(re.findall(r'href="(s\d{4}[a-zA-Z_]*)\.hea"', html))))
        if not records:
            return 'Nincs ez a páciens'

        mentett_fajlok = []
        for file_name in records:
            try:
                record = wfdb.rdrecord(record_name=file_name, pn_dir=full_online_dir)
                valaszthato_adatok = []
                for v in keresett_vezetesek:
                    if v in ptb_sorrend:
                        valaszthato_adatok.append(ptb_sorrend[v])

                if not valaszthato_adatok:
                    print(f" Hibás vezetések {file_name} fájlhoz.")
                    continue

                veg_index = int(masodperc * record.fs)
                idovonal = np.arange(veg_index) / record.fs
                sorok_szama = len(valaszthato_adatok)
                fig, axes = plt.subplots(nrows=sorok_szama, ncols=1, figsize=(15, 2.5 * sorok_szama), sharex=True)

                if sorok_szama == 1:
                    axes = [axes]

                for i, info in enumerate(valaszthato_adatok):
                    ax = axes[i]
                    adat_oszlop = info['idx']
                    hivatalos_nev = info['nev']
                    ax.plot(idovonal, record.p_signal[:veg_index, adat_oszlop], color='black', linewidth=1)
                    ax.set_title(f'Vezetés: {hivatalos_nev}', loc='left', fontsize=12, fontweight='bold')
                    ax.grid(True, which='major', color='red', linestyle='-', linewidth=0.8, alpha=0.5)
                    ax.grid(True, which='minor', color='red', linestyle='-', linewidth=0.3, alpha=0.2)
                    ax.minorticks_on()
                    ax.set_ylabel('mV')

                plt.xlabel('Idő (másodperc)')
                plt.tight_layout()
                fajlnev = f"paciens_{paciens_str}_{file_name}_ekg.png"
                plt.savefig(fajlnev, dpi=300)
                plt.close()
                print(f"  Mentve: {fajlnev}")
                mentett_fajlok.append(fajlnev)

            except Exception as e_belso:
                print(f"  Hiba {file_name} fájl mentésekor: {e_belso}")
                continue
        return f"{len(mentett_fajlok)} kép mentve  a(z) {paciens_str} pácienshez"
    except Exception as e:
        return f"Hiba történt a mappa elérése közben: {e}"


#felvétel mint számsorozat
def ekg_szamsor(sorszam, rekord_nev, vezetes, kezdo_mp, hossz_mp):
    paciens_str = str(sorszam).zfill(3)
    full_online_dir = f'ptbdb/1.0.0/patient{paciens_str}'
    ptb_sorrend = {
        'i': 0, 'ii': 1, 'iii': 2, '1': 0, '2': 1, '3': 2, 'avr': 3, 'avl': 4, 'avf': 5,
        'v1': 6, 'v2': 7, 'v3': 8, 'v4': 9, 'v5': 10, 'v6': 11, 'vx': 12, 'vy': 13, 'vz': 14}

    if vezetes not in ptb_sorrend:
        raise ValueError("Ismeretlen vezetés név.")

    idx = ptb_sorrend[vezetes.lower()]

    try:
        record = wfdb.rdrecord(record_name=rekord_nev, pn_dir=full_online_dir)
        fs = record.fs
        start_idx = int(kezdo_mp * fs)
        end_idx = int((kezdo_mp + hossz_mp) * fs)
        szamsor = record.p_signal[start_idx:end_idx, idx]
        szamsor = np.nan_to_num(szamsor)
        return szamsor, fs

    except Exception as e:
        print(f"Hiba a kinyerés során: {e}")
        return None, None


def fiktiv_szivveres(frekvencia, hossz, stresszes=False):
    t = np.linspace(0, 300, hossz)
    zaj_szint = 0.1 if stresszes else 0.2
    jel = 0.5 * np.sin(2 * np.pi * frekvencia * t) + zaj_szint * np.random.normal(0, 1, hossz)
    return jel

def rekord_lista(sorszam):
    paciens_str = str(sorszam).zfill(3)
    full_path = f"ptbdb/1.0.0/patient{paciens_str}"
    url = f"https://physionet.org/files/{full_path}/"
    try:
        with urllib.request.urlopen(url) as response:
            html = response.read().decode('utf-8')
        rekord_lista = sorted(list(set(re.findall(r'href="(s\d{4}[a-zA-Z_]*)\.hea"', html))))
        return rekord_lista
    except:
        return []
