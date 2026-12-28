import numpy as np
import matplotlib.pyplot as plt
from fuggvenyek import ekg_szamsor, fiktiv_szivveres, rekord_lista

def kvantalas(lista, k, print_info=False):
    if print_info:
        print(f'Min: {min(lista):.4f}, Max: {max(lista):.4f}')
        print(f'Sávszélesség: {round((max(lista) - min(lista)) / k, 4)}')
    savok = np.linspace(min(lista), max(lista), k + 1)
    allapotok = np.digitize(lista, savok) - 1
    return np.clip(allapotok, 0, k - 1)

def matrix_epites(allapotok, k):
    tpm = np.zeros((k, k))
    for i in range(len(allapotok) - 1):
        x, y = allapotok[i], allapotok[i + 1]
        tpm[x, y] += 1
    return tpm

def matrix_normalizalas(tpm):
    sor_osszegek = tpm.sum(axis=1)
    sor_osszegek[sor_osszegek == 0] = 1
    return tpm / sor_osszegek[:, np.newaxis]


pontok = None
szerver_elerheto = False
PTB_VEZETESEK = ['i', 'ii', 'iii', 'avr', 'avl', 'avf', 'v1', 'v2', 'v3', 'v4', 'v5', 'v6', 'vx', 'vy', 'vz']
paciens_id = int(input("Páciens sorszáma (1-294): "))
rekordok = rekord_lista(paciens_id)

if rekordok:
    print(f"\nElérhető rekordok a(z) {paciens_id}. pácienshez:")
    for idx, nev in enumerate(rekordok, 1):
        print(f"{idx}.: {nev}")

    valasztott_idx = int(input("Válaszd ki a rekord sorszámát: ")) - 1
    rekord = rekordok[valasztott_idx]
    print(f"\nMegadható vezetések: ({', '.join(PTB_VEZETESEK)})")
    vezetes = input("Vezetés: ").lower()
    pontok, fs = ekg_szamsor(paciens_id, rekord, vezetes, 0, 10)
    if pontok is not None:
        szerver_elerheto = True
        print("Siker: Valós adatok betöltve.")

if not szerver_elerheto:
    print("\nPhysioNet nem elérhető vagy nem választottál, váltás fiktív módra...")
    f_paciens = int(input("Fiktív páciens sorszáma (1-10): "))
    f_felvetel = int(input("Felvétel (1=Normál, 2=Normál, 3=Stresszes): "))

    alap_f = 1.0 + (f_paciens * 0.05)
    is_stressz = (f_felvetel == 3)
    frek = alap_f * 1.2 if is_stressz else alap_f
    pontok = fiktiv_szivveres(frek, 100000, is_stressz)
    print("Siker: Fiktív adatok betöltve.")

if pontok is not None and len(pontok) > 0:
    k = 20
    hossz_sec = len(pontok) / fs
    allapotok = kvantalas(pontok, k, print_info=True)
    gyakorisagi_matrix = matrix_epites(allapotok, k)
    valoszinusegi_matrix = matrix_normalizalas(gyakorisagi_matrix)
    plt.figure(figsize=(8, 6))
    plt.imshow(valoszinusegi_matrix, cmap='hot', interpolation='nearest')
    plt.colorbar(label='Átmenet valószínűsége')
    forras = "PhysioNet" if szerver_elerheto else "Fiktív (Szimulált)"
    plt.title(f"Szív-szignatúra - {forras} (k={k})\nFelvétel hossza: {hossz_sec:.2f} másodperc")
    plt.xlabel("Következő állapot")
    plt.ylabel("Jelenlegi állapot")
    plt.show()