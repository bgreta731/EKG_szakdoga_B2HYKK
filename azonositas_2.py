import os
import numpy as np
import pandas as pd
from fuggvenyek import ekg_szamsor, rekord_lista
import glob
from scipy.signal import butter, filtfilt, iirnotch
ALAP_MAPPA = r"C:\Users\ditti\Desktop\g\uni\SZAKDOLGOZAT\MAIN\ECG"

def kvantalas(lista, k):
    min_val = np.min(lista)
    max_val = np.max(lista)
    if min_val == max_val:
        return np.zeros(len(lista), dtype=int)
    allapotok = np.floor((lista - min_val) / (max_val - min_val) * k).astype(int)
    return np.clip(allapotok, 0, k - 1)

def matrix_epites(allapotok, k):
    idx = allapotok[:-1] * k + allapotok[1:]
    tpm = np.bincount(idx, minlength=k * k).reshape(k, k)
    return tpm

def matrix_normalizalas(tpm):
    sor_osszegek = tpm.sum(axis=1)
    sor_osszegek[sor_osszegek == 0] = 1
    return tpm / sor_osszegek[:, np.newaxis]

def legjobb_ket_talalat(uj_matrix, referenciak):
    eredmenyek = []
    for ref_paciens, ref_matrix in referenciak.items():
        tavolsag = np.linalg.norm(uj_matrix - ref_matrix)
        eredmenyek.append((ref_paciens, tavolsag))
    eredmenyek.sort(key=lambda x: x[1])
    if len(eredmenyek) == 0:
        return (None, float("inf")), (None, float("inf"))
    if len(eredmenyek) == 1:
        return eredmenyek[0], (None, float("inf"))
    return eredmenyek[0], eredmenyek[1]

def dontes_kuszobbel(uj_matrix, referenciak, abs_kuszob=2.07, margin_kuszob=0.02):
    (best_paciens, best_dist), (second_paciens, second_dist) = legjobb_ket_talalat(uj_matrix, referenciak)
    if best_paciens is None:
        return None, None, float("inf"), None, float("inf"), "bizonytalan"
    if best_dist > abs_kuszob:
        return None, best_paciens, best_dist, second_paciens, second_dist, "bizonytalan"
    if (second_dist - best_dist) < margin_kuszob:
        return None, best_paciens, best_dist, second_paciens, second_dist, "bizonytalan"
    return best_paciens, best_paciens, best_dist, second_paciens, second_dist, "elfogadva"

def alapvonal_szures(jel, fs):
    cutoff = 0.5
    if fs is not None:
        b, a = butter(n1, cutoff / (fs / 2), btype='high')
        szurt = filtfilt(b, a, jel)
    f0 = 50.0
    Q = 30.0
    b_notch, a_notch = iirnotch(f0, Q, fs)
    szurt = filtfilt(b_notch, a_notch, szurt)
    cutoff_low = 40.0
    b_low, a_low = butter(n2, cutoff_low / (fs / 2), btype='low')
    szurt = filtfilt(b_low, a_low, szurt)
    return szurt

teljes_paciens_lista = [104, 105, 116, 117, 121, 122, 131, 150, 155, 156, 165, 166, 169, 170, 172, 173, 174, 180,
                               182, 184, 185, 198, 214, 229, 233, 234, 235, 236, 237, 238, 239, 240, 241, 242, 243, 244,
                               245, 246, 247, 248, 249, 251, 252, 255, 260, 263, 264, 266, 267, 277, 279, 284]
teszt_paciensek1 = [5, 7, 8, 11, 17, 23]
teszt_paciensek2 = [31, 32, 33, 42, 73]
teszt_paciensek3 = [93, 180, 233, 279]
aktualis_teszt_lista = teljes_paciens_lista
vezetes = 'ii'
k = 40
abs_kuszob = 1.9
margin_kuszob = 0.02
n1 = 1
n2 = 1

def azonositas_teszt():
    referenciak = {}
    referencia_rekordok = {}

    # Referenciák betöltése
    for p in teljes_paciens_lista:
        mappa = os.path.join(
            ALAP_MAPPA,
            'adatok',
            f"paciens_{str(p).zfill(3)}"
        )
        print(
            f"\nBetöltött referenciák: {len(referenciak)} / "
            f"{len(teljes_paciens_lista)}"
        )
        print("Hiányzó referenciák:", sorted(set(teljes_paciens_lista) - set(referenciak)))

        # A rekord neve változó, ezért helyettesítő karaktert használunk.
        utvonal = glob.glob(
            os.path.join(
                mappa,
                f"k{k}_referencia_VEGLEGES2_*.npy"
            )
        )

        if len(utvonal) == 0:
            print(
                f"Hiba: A(z) {p}. páciens referenciafájlja "
                f"nem található ({mappa})."
            )
            continue

        if len(utvonal) > 1:
            print(
                f"Figyelem: A(z) {p}. pácienshez több referenciafájl "
                f"is van, az elsőt töltöm be: {utvonal[0]}"
            )

        referencia_fajl = utvonal[0]
        referenciak[p] = np.load(referencia_fajl)

        # A referenciafájl nevéből kinyerjük a rekord azonosítóját.
        fajl_alap = os.path.splitext(
            os.path.basename(referencia_fajl)
        )[0]

        prefix = f"k{k}_referencia_VEGLEGES2_"

        if fajl_alap.startswith(prefix):
            referencia_rekordok[p] = fajl_alap[len(prefix):]

    osszes_teszt = 0
    sikeres_azonositas = 0
    bizonytalan_esetek = 0
    excel_adatok = []

    TESZT_KEZDET_MP = 60
    TESZT_VEG_MP = 120
    MIN_TESZT_HOSSZ_MP = 55

    print("\nSzemélyazonosítás indítása (Dupla szűréssel)...")

    for valos_paciens in aktualis_teszt_lista:
        rekordok = rekord_lista(valos_paciens)

        if not rekordok:
            print(f"[NINCS FELVÉTEL] Páciens: {valos_paciens:03d}")
            continue

        print(
            f"[VIZSGÁLAT] Páciens: {valos_paciens:03d} | "
            f"Felvételek száma: {len(rekordok)}"
        )

        for rekord in rekordok:
            pontok, fs = ekg_szamsor(
                valos_paciens,
                rekord,
                vezetes,
                TESZT_KEZDET_MP,
                TESZT_VEG_MP - TESZT_KEZDET_MP
            )

            if pontok is None or fs is None or len(pontok) == 0:
                print(
                    f"[KIHAGYVA] Sikertelen beolvasás: "
                    f"{valos_paciens} / {rekord}"
                )
                continue

            # Legalább 55 másodpercnyi jel szükséges.
            min_mintaszam = int(MIN_TESZT_HOSSZ_MP * fs)

            if len(pontok) < min_mintaszam:
                print(
                    f"[KIHAGYVA] Rövid tesztjel: "
                    f"{valos_paciens} / {rekord} "
                    f"({len(pontok) / fs:.2f} mp)"
                )
                continue

            # Szűrés csak azután, hogy ellenőriztük a jel hosszát.
            pontok = alapvonal_szures(pontok, fs)

            if pontok is None or len(pontok) == 0:
                continue

            # Állapotkvantálás és átmenetmátrix létrehozása.
            allapotok = kvantalas(pontok, k)
            gyakorisagi = matrix_epites(allapotok, k)
            uj_matrix = matrix_normalizalas(gyakorisagi)

            # Személyazonosítás.
            (
                tippelt_paciens,
                best_paciens,
                best_dist,
                second_paciens,
                second_dist,
                statusz
            ) = dontes_kuszobbel(
                uj_matrix,
                referenciak,
                abs_kuszob=abs_kuszob,
                margin_kuszob=margin_kuszob
            )

            osszes_teszt += 1

            excel_adatok.append({
                'Vizsgált páciens': str(valos_paciens).zfill(3),
                'Vizsgált felvétel': rekord,
                'Tipp': (
                    'bizonytalan'
                    if tippelt_paciens is None
                    else str(tippelt_paciens).zfill(3)
                ),
                'Legjobb páciens': (
                    None
                    if best_paciens is None
                    else str(best_paciens).zfill(3)
                ),
                'Legjobb távolság': best_dist,
                'Második páciens': (
                    None
                    if second_paciens is None
                    else str(second_paciens).zfill(3)
                ),
                'Második távolság': second_dist,
                'Státusz': statusz
            })

            if tippelt_paciens is None:
                bizonytalan_esetek += 1

                print(
                    f"[BIZONYTALAN] Páciens: "
                    f"{str(valos_paciens).zfill(3)} | "
                    f"Rekord: {rekord} -> "
                    f"a két legközelebbi jelölt: "
                    f"{str(best_paciens).zfill(3) if best_paciens is not None else 'N/A'} "
                    f"(d={best_dist:.4f}) és "
                    f"{str(second_paciens).zfill(3) if second_paciens is not None else 'N/A'} "
                    f"(d={second_dist:.4f})"
                )

            elif tippelt_paciens == valos_paciens:
                sikeres_azonositas += 1

                print(
                    f"[SIKER] Páciens: "
                    f"{str(valos_paciens).zfill(3)} | "
                    f"Rekord: {rekord} -> "
                    f"Helyes azonosítás! "
                    f"(Távolság: {best_dist:.4f})"
                )

            else:
                print(
                    f"[HIBA] Páciens: "
                    f"{str(valos_paciens).zfill(3)} | "
                    f"Rekord: {rekord} -> "
                    f"Hibás tipp: "
                    f"{str(tippelt_paciens).zfill(3)} "
                    f"(Távolság: {best_dist:.4f})"
                )

    if excel_adatok:
        df = pd.DataFrame(excel_adatok)

        df.to_excel(
            f"eredmenyek_k{k}_nhigh{n1}_nlow{n2}_"
            f"kuszob{abs_kuszob}_SZURT.xlsx",
            index=False
        )

    print("\n--- Összesítés ---")
    print(f"Összes teszt: {osszes_teszt}")
    print(f"Sikeres azonosítás: {sikeres_azonositas}")
    print(f"Bizonytalan esetek: {bizonytalan_esetek}")
    print(f"Hibás azonosítás: {osszes_teszt - sikeres_azonositas - bizonytalan_esetek}")


if __name__ == "__main__":
    azonositas_teszt()