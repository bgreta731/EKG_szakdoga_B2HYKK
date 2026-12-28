from pathlib import Path
import csv
import matplotlib.pyplot as plt
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
import json
import re
import time
import wfdb
from wfdb import processing
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.signal import butter, sosfiltfilt
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from fuggvenyek import ekg_szamsor

PTB_ADATBAZIS = "ptbdb/1.0.0"
PACIENSLISTA = (104, 105, 116, 117, 121, 122, 131, 150, 155, 156, 165, 166, 169, 170, 172, 173, 174, 180,
                               182, 184, 185, 198, 214, 229, 233, 234, 235, 236, 237, 238, 239, 240, 241, 242, 243, 244,
                               245, 246, 247, 248, 249, 251, 252, 255, 260, 263, 264, 266, 267, 277, 279, 284)
VEZETES = "ii"
KEZDO_MP = 0.0
HOSSZ_MP = 60.0
ALSO_HATAR_HZ = 0.5
FELSO_HATAR_HZ = 40.0
BAL_ARANY = 0.40
JOBB_ARANY = 0.60
SZURO_REND = 4
EREDMENYMAPPA = Path("szures_eredmenyek_7")

HANKEL_ABLAK_MP = 0.10
ALTER_DIMENZIO = 5
MIN_UTES_HOSSZ_MP = 0.25
MAX_UTES_HOSSZ_MP = 2.50
MIN_JELTARTOMANY_MV = 0.01
CSOPORT_TAVOLSAG_KUSZOB = 0.25

HANKEL_ELLENORZESMAPPA = Path("hankel_ellenorzesek7")
MAX_MEGJELENITET_ELFOGADOTT = 12
MAX_MEGJELENITET_HIBAS = 20

MIN_CSOPORT_ELEMSZAM = 2
MAX_MEGJELENITET_REFERENCIACSOPORT = 6

JELLEMZO_RS = "rs"
JELLEMZO_AMPLITUDO = "amplitudo"
JELLEMZO_QRS_POLARITAS = "qrs_polaritas"
KOMBINALT_JELLEMZOK = (JELLEMZO_RS,JELLEMZO_QRS_POLARITAS,JELLEMZO_AMPLITUDO)
JELLEMZO_NEVEK = {JELLEMZO_RS:"R/S arány",JELLEMZO_QRS_POLARITAS:"QRS-polaritási index",JELLEMZO_AMPLITUDO:"QRS csúcstól csúcsig amplitúdó"}
JELLEMZO_MINOSEGI_KULCSOK = {JELLEMZO_RS:"s_amplitudo_arany",JELLEMZO_QRS_POLARITAS:"polaritasi_ero",JELLEMZO_AMPLITUDO:"perem_elteres_mv"}
POZITIV_JELLEMZOK = {JELLEMZO_RS,JELLEMZO_AMPLITUDO}
REFERENCIA_MAPPA = Path("kombinalt_NEW")
REFERENCIA_FAJL_AZONOSITO = "kombinalt"
REFERENCIA_FORMATUM_VERZIO = "top2_kozos_suly_v1"
REFERENCIA_NAPLO = REFERENCIA_MAPPA / "referencia_generalasi_naplo.csv"
PTB_REKORDLISTA_CACHE = Path("ptb_rekordlista_cache.json")
ADATLETOLTES_PROBAK = 4
ADATLETOLTES_VARAKOZAS_MP = 2.0

MORFOLOGIAI_KIUGRO_SZURES = True
KIUGRO_MAD_SZORZO = 6.0
MIN_KIUGRO_TOBBLET = 0.03
MAX_KIUGRO_ARANY = 0.05
MIN_MEGMARADO_UTES = 3

MIN_MEGMENTENDO_KIUGRO_CSOPORT = 3
KIUGRO_CSOPORT_TAVOLSAG_KUSZOB = 0.08

S_ABLAK_KEZDET_MP = 0.005
S_ABLAK_VEG_MP = 0.120
R_S_SIMITAS_MP = 0.010
MIN_S_AMPLITUDO_ARANY = 0.02

JELLEMZO_SIMITAS_MP = 0.010
BAZIS_PEREM_MP = 0.080
MAX_BAZIS_ELTERES_MV = 0.10
MAX_BAZIS_ELTERES_ARANY = 0.20
QRS_KERES_BAL_MP = 0.120
QRS_KERES_JOBB_MP = 0.180
QRS_AMPLITUDO_KUSZOB_ARANY = 0.08
QRS_DERIVALT_KUSZOB_ARANY = 0.10
QRS_CSEND_MIN_MP = 0.012
MIN_QRS_SZELESSEG_MP = 0.040
MAX_QRS_SZELESSEG_MP = 0.200
MIN_QRS_AMPLITUDO_MV = 0.02

DETEKTALASI_HIBA_MIATT_ELUTASITAS = False
MIN_DETEKTALASI_LEFEDETTSEG = 0.80
MAX_SZELSO_RR_ARANY = 3.0
MAX_BELSO_RR_ARANY = 3.0
MIN_TALALATI_ARANY = 0.75

_PTB_REKORDLISTA_MEMORIA: list[str] | None = None

def ptb_rekordlista_betoltese() -> list[str]:
    global _PTB_REKORDLISTA_MEMORIA
    if _PTB_REKORDLISTA_MEMORIA is not None:
        return _PTB_REKORDLISTA_MEMORIA
    utolso_hiba = ""
    for proba in range(1,ADATLETOLTES_PROBAK + 1):
        try:
            rekordok = sorted(str(nev) for nev in wfdb.get_record_list(PTB_ADATBAZIS))
            if not rekordok or not all("/" in nev for nev in rekordok):
                raise ValueError("A PTB rekordlistája üres vagy hibás formátumú.")
            PTB_REKORDLISTA_CACHE.write_text(json.dumps(rekordok,ensure_ascii=False,indent=2),encoding="utf-8")
            _PTB_REKORDLISTA_MEMORIA = rekordok
            return rekordok
        except Exception as hiba:
            utolso_hiba = str(hiba)
            if proba < ADATLETOLTES_PROBAK:
                varakozas = ADATLETOLTES_VARAKOZAS_MP * proba
                print(f"[REKORDLISTA ÚJRAPRÓBÁLKOZÁS] {proba}/{ADATLETOLTES_PROBAK}, várakozás={varakozas:.0f} s")
                time.sleep(varakozas)
    if PTB_REKORDLISTA_CACHE.exists():
        rekordok = json.loads(PTB_REKORDLISTA_CACHE.read_text(encoding="utf-8"))
        if isinstance(rekordok,list) and rekordok:
            print(f"[REKORDLISTA CACHE] A PhysioNet helyett a helyi lista használata: {PTB_REKORDLISTA_CACHE}")
            _PTB_REKORDLISTA_MEMORIA = sorted(str(nev) for nev in rekordok)
            return _PTB_REKORDLISTA_MEMORIA
    raise RuntimeError(f"A PTB rekordlistája nem tölthető le, és nincs használható cache. Utolsó hiba: {utolso_hiba}")

def ptb_rekordok(paciens_id: int) -> list[str]:
    prefix = f"patient{paciens_id:03d}/"
    return sorted(
        teljes_nev.split("/", maxsplit=1)[1]
        for teljes_nev in ptb_rekordlista_betoltese()
        if teljes_nev.startswith(prefix))

def ekg_szamsor_ujraprobalkozassal(paciens_id: int,rekord_nev: str,kezdo_mp: float,hossz_mp: float):
    utolso_hiba = "Az ekg_szamsor() nem tudta betölteni a jelet."
    for proba in range(1,ADATLETOLTES_PROBAK + 1):
        try:
            jel,fs = ekg_szamsor(sorszam=paciens_id,rekord_nev=rekord_nev,vezetes=VEZETES,kezdo_mp=kezdo_mp,hossz_mp=hossz_mp)
            if jel is not None and fs is not None:
                return jel,fs
        except Exception as hiba:
            utolso_hiba = str(hiba)
        if proba < ADATLETOLTES_PROBAK:
            varakozas = ADATLETOLTES_VARAKOZAS_MP * proba
            print(f"    [ADATLETÖLTÉS ÚJRAPRÓBÁLKOZÁS] {rekord_nev}: {proba}/{ADATLETOLTES_PROBAK}, várakozás={varakozas:.0f} s")
            time.sleep(varakozas)
    raise RuntimeError(utolso_hiba)

def butterworth_szures(jel: np.ndarray, fs: float) -> np.ndarray:
    jel = np.asarray(jel, dtype=float)
    if FELSO_HATAR_HZ >= fs / 2:
        raise ValueError(
            "A felső határnak kisebbnek kell lennie a Nyquist-frekvenciánál.")
    sos = butter(N=SZURO_REND, Wn=[ALSO_HATAR_HZ, FELSO_HATAR_HZ],
        btype="bandpass", fs=fs, output="sos",)
    return sosfiltfilt(sos, jel)

def r_csucsok_keresese(jel: np.ndarray, fs: float,) -> np.ndarray:
    jel = np.asarray(jel,  dtype=float,)
    if jel.ndim != 1:
        raise ValueError("Az R-csúcs-kereséshez egydimenziós jel szükséges.")
    if jel.size == 0:
        raise ValueError("Az R-csúcs-kereséshez kapott jel üres.")
    if not np.all(np.isfinite(jel)):
        raise ValueError("Az EKG-jel NaN vagy végtelen értéket tartalmaz." )
    if fs <= 0:
        raise ValueError( "A mintavételi frekvenciának pozitívnak kell lennie." )
    detektor_neve = "XQRS"
    qrs_pontok = processing.xqrs_detect( sig=jel, fs=fs,learn=True, verbose=False )
    qrs_pontok = np.asarray(qrs_pontok, dtype=int,)
    if qrs_pontok.size < 3:
        erzekeny_beallitas = processing.XQRS.Conf(hr_init=75, hr_max=220, hr_min=25,
            qrs_width=0.12, qrs_thr_init=0.02,  qrs_thr_min=0.005, ref_period=0.20, t_inspect_period=0,)
        qrs_pontok = processing.xqrs_detect(sig=jel, fs=fs, conf=erzekeny_beallitas, learn=False, verbose=False,)
        qrs_pontok = np.asarray( qrs_pontok,  dtype=int,)
        detektor_neve = "érzékeny XQRS"
    if qrs_pontok.size < 3:
        print("Az XQRS nem talált elegendő - GQRS kipróbálása.")
        qrs_pontok = processing.gqrs_detect( sig=jel,  fs=fs, )
        qrs_pontok = np.asarray( qrs_pontok,dtype=int,)
        detektor_neve = "GQRS"
    if qrs_pontok.size < 3:
        raise ValueError(f"Sem az XQRS, sem a GQRS nem talált legalább 3 QRS-komplexumot. Találatok: {qrs_pontok.size}. "
            f"Jeltartomány: {np.min(jel):.4f}–{np.max(jel):.4f} mV.")
    keresesi_sugar = max(1,int(round(0.10 * fs)),)
    simito_ablak = max(1, int(round(0.05 * fs)),)
    r_csucsok = processing.correct_peaks(sig=jel, peak_inds=qrs_pontok, search_radius=keresesi_sugar, smooth_window_size=simito_ablak, peak_dir="up",)
    r_csucsok = np.asarray(r_csucsok,dtype=int,)
    r_csucsok = np.unique(r_csucsok)
    r_csucsok = r_csucsok[(r_csucsok >= 0) & (r_csucsok < jel.size)]
    if r_csucsok.size < 3:
        raise ValueError(f"A {detektor_neve} {qrs_pontok.size} QRS-pontot talált, de csak {r_csucsok.size} R-csúcs maradt a pontosítás után.")
    if np.any(np.diff(r_csucsok) <= 0):
        raise ValueError("Az R-csúcsok nem növekvő időrendi sorrendben vannak.")
    print(f"  [DETEKTOR] {detektor_neve}: {r_csucsok.size} R-csúcs")
    return r_csucsok

def detektalasi_minoseg_ellenorzese(
    r_csucsok: np.ndarray,
    jel_hossza: int,
    fs: float,
) -> dict:
    r_csucsok = np.asarray(r_csucsok, dtype=int)
    if jel_hossza <= 0:
        raise ValueError("A jel hossza nem lehet nulla vagy negatív.")
    if fs <= 0:
        raise ValueError("A mintavételi frekvenciának pozitívnak kell lennie.")
    if r_csucsok.size < 3:
        return {
            "megbizhato": False,
            "hibaokok": ["Háromnál kevesebb R-csúcs áll rendelkezésre."],
            "r_csucsok_szama": int(r_csucsok.size),
        }
    if np.any(r_csucsok < 0) or np.any(r_csucsok >= jel_hossza):
        return {
            "megbizhato": False,
            "hibaokok": ["Legalább egy R-csúcs a jel határain kívülre esik."],
            "r_csucsok_szama": int(r_csucsok.size),
        }
    if np.any(np.diff(r_csucsok) <= 0):
        return {
            "megbizhato": False,
            "hibaokok": ["Az R-csúcsok nem szigorúan növekvő sorrendben vannak."],
            "r_csucsok_szama": int(r_csucsok.size),
        }

    rr_mintak = np.diff(r_csucsok)
    median_rr_minta = float(np.median(rr_mintak))
    if median_rr_minta <= 0:
        return {
            "megbizhato": False,
            "hibaokok": ["A medián RR-távolság nem pozitív."],
            "r_csucsok_szama": int(r_csucsok.size),
        }

    median_rr_mp = median_rr_minta / fs
    jel_hossz_mp = jel_hossza / fs
    elso_r_elotti_res_mp = float(r_csucsok[0] / fs)
    utolso_r_utani_res_mp = float((jel_hossza - 1 - r_csucsok[-1]) / fs)
    elso_res_rr_arany = elso_r_elotti_res_mp / median_rr_mp
    utolso_res_rr_arany = utolso_r_utani_res_mp / median_rr_mp
    rr_aranyok = rr_mintak / median_rr_minta
    maximalis_rr_arany = float(np.max(rr_aranyok))
    hosszu_rr_szakaszok = int(np.sum(rr_aranyok > MAX_BELSO_RR_ARANY))
    vart_utesek_szama = jel_hossz_mp / median_rr_mp
    talalati_arany = float(min(1.0, r_csucsok.size / vart_utesek_szama))

    lefedesi_sugar = max(1, int(round(0.75 * median_rr_minta)))
    intervallumok = []
    for r_csucs in r_csucsok:
        kezdet = max(0, int(r_csucs) - lefedesi_sugar)
        veg = min(jel_hossza, int(r_csucs) + lefedesi_sugar + 1)
        intervallumok.append((kezdet, veg))

    egyesitett_hossz = 0
    aktualis_kezdet, aktualis_veg = intervallumok[0]
    for kezdet, veg in intervallumok[1:]:
        if kezdet <= aktualis_veg:
            aktualis_veg = max(aktualis_veg, veg)
        else:
            egyesitett_hossz += aktualis_veg - aktualis_kezdet
            aktualis_kezdet, aktualis_veg = kezdet, veg
    egyesitett_hossz += aktualis_veg - aktualis_kezdet
    lefedettseg = float(egyesitett_hossz / jel_hossza)

    hibaokok: list[str] = []
    if lefedettseg < MIN_DETEKTALASI_LEFEDETTSEG:
        hibaokok.append(
            f"Az R-csúcsok időbeli lefedettsége csak {100 * lefedettseg:.1f}%."
        )
    if elso_res_rr_arany > MAX_SZELSO_RR_ARANY:
        hibaokok.append(
            f"Az első R-csúcs előtt {elso_r_elotti_res_mp:.2f} s telt el, "
            f"ami a medián RR {elso_res_rr_arany:.1f}-szerese."
        )
    if utolso_res_rr_arany > MAX_SZELSO_RR_ARANY:
        hibaokok.append(
            f"Az utolsó R-csúcs után {utolso_r_utani_res_mp:.2f} s maradt, "
            f"ami a medián RR {utolso_res_rr_arany:.1f}-szerese."
        )
    if maximalis_rr_arany > MAX_BELSO_RR_ARANY:
        hibaokok.append(
            f"A legnagyobb belső RR-távolság a medián RR "
            f"{maximalis_rr_arany:.1f}-szerese."
        )
    if talalati_arany < MIN_TALALATI_ARANY:
        hibaokok.append(
            f"A becsült ütéseknek csak {100 * talalati_arany:.1f}%-át "
            "sikerült megtalálni."
        )

    return {
        "megbizhato": not hibaokok,
        "hibaokok": hibaokok,
        "r_csucsok_szama": int(r_csucsok.size),
        "jel_hossz_mp": float(jel_hossz_mp),
        "median_rr_mp": float(median_rr_mp),
        "elso_r_elotti_res_mp": elso_r_elotti_res_mp,
        "utolso_r_utani_res_mp": utolso_r_utani_res_mp,
        "elso_res_rr_arany": float(elso_res_rr_arany),
        "utolso_res_rr_arany": float(utolso_res_rr_arany),
        "maximalis_rr_mp": float(np.max(rr_mintak) / fs),
        "maximalis_rr_arany": maximalis_rr_arany,
        "hosszu_rr_szakaszok": hosszu_rr_szakaszok,
        "talalati_arany": talalati_arany,
        "idobeli_lefedettseg": lefedettseg,
    }

def dinamikus_hatarok(r_csucsok: np.ndarray, jobb_arany: float = JOBB_ARANY,) -> np.ndarray:
    r_csucsok = np.asarray(r_csucsok,dtype=int,)
    rr_tavolsagok = np.diff(r_csucsok)
    hatarok = (r_csucsok[:-1] + np.rint(jobb_arany * rr_tavolsagok).astype(int))
    return hatarok

def szivveresek_dinamikus_kivagasa(jel: np.ndarray, r_csucsok: np.ndarray, fs:float, jobb_arany: float = JOBB_ARANY,) -> list[dict]:
    jel = np.asarray(jel, dtype=float)
    r_csucsok = np.asarray(r_csucsok, dtype=int)
    hatarok = dinamikus_hatarok(r_csucsok=r_csucsok, jobb_arany=jobb_arany)
    szivveresek: list[dict] = []
    for i in range(1, r_csucsok.size - 1):
        elozo_r = int(r_csucsok[i-1])
        aktualis_r = int(r_csucsok[i])
        kovetkezo_r = int(r_csucsok[i+1])
        kezdet = int(hatarok[i-1])
        veg = int(hatarok[i])
        elozo_rr = aktualis_r - elozo_r
        kovetkezo_rr = kovetkezo_r - aktualis_r
        if kezdet < 0:
            continue
        if veg > jel.size:
            continue
        if kezdet >= veg:
            continue
        if not kezdet <= aktualis_r < veg:
            continue
        szivveres = jel[kezdet:veg].copy()
        if szivveres.size == 0:
            continue
        szivveresek.append({
            "jel": szivveres,
            "r_csucs_globalis": aktualis_r,
            "r_csucs_helyi": aktualis_r - kezdet,
            "kezdet": kezdet,
            "veg": veg,
            "elozo_rr_minta": elozo_rr,
            "kovetkezo_rr_minta": kovetkezo_rr,
            "elozo_rr_mp": elozo_rr / fs,
            "kovetkezo_rr_mp": kovetkezo_rr / fs,
            "hossz_minta": szivveres.size,
            "hossz_mp": szivveres.size / fs,})
    if not szivveresek:
        raise ValueError("Egy szívverést sem sikerült kivágni")
    return szivveresek

def szivveres_technikai_ellenorzese(szivveres_adat: dict,fs: float, hankel_ablak: int) -> list[str]:
    hibak: list[str] = []
    jel = np.asarray(szivveres_adat["jel"], dtype=float)
    if jel.ndim != 1:
        hibak.append("A szívverés nem egydimenziós.")
        return hibak

    if jel.size == 0:
        hibak.append("A szívverés üres.")
        return hibak

    if not np.all(np.isfinite(jel)):
        hibak.append("A szívverés NaN vagy végtelen értéket tartalmaz.")
    if jel.size < hankel_ablak:
        hibak.append(f"A szívverés {jel.size} mintás, de a Hankel-ablak {hankel_ablak} mintás.")
    hossz_mp = jel.size / fs
    if hossz_mp < MIN_UTES_HOSSZ_MP:
        hibak.append(f"A szívverés túl rövid: {hossz_mp:.3f} s.")
    if hossz_mp > MAX_UTES_HOSSZ_MP:
        hibak.append(f"A szívverés túl hosszú: {hossz_mp:.3f} s.")
    r_helyi = int(szivveres_adat["r_csucs_helyi"])
    if not 0 <= r_helyi < jel.size:
        hibak.append("Az R-csúcs indexe a szívverés határain kívülre esik.")
    else:
        helyi_sugar = max(1, int(round(0.015 * fs)))
        helyi_kezdet = max( 0,r_helyi - helyi_sugar )
        helyi_veg = min(jel.size, r_helyi + helyi_sugar + 1)
        helyi_maximum = float(np.max(jel[helyi_kezdet:helyi_veg]))
        teljes_tartomany = float(np.ptp(jel))
        tolerancia = max(1e-9,0.02 * teljes_tartomany,)
        if jel[r_helyi] < helyi_maximum - tolerancia:
            hibak.append( "A megjelölt R-csúcs nem helyi maximum.")
    jeltartomany = float(np.ptp(jel))
    if jeltartomany < MIN_JELTARTOMANY_MV:
        hibak.append( f"A szívverés túl lapos: {jeltartomany:.6f} mV tartomány.")
    kezdet = int(szivveres_adat["kezdet"])
    veg = int(szivveres_adat["veg"])
    if kezdet < 0 or veg <= kezdet:
        hibak.append("A szívverés kivágási határai érvénytelenek.")
    return hibak

def hankel_matrix(szivveres: np.ndarray, hankel_ablak: int) -> np.ndarray:
    szivveres = np.asarray( szivveres, dtype=float)
    if szivveres.ndim != 1:
        raise ValueError( "A Hankel-mátrixhoz egydimenziós jel szükséges.")
    if szivveres.size < hankel_ablak:
        raise ValueError("A szívverés rövidebb a Hankel-ablaknál.")
    csuszo_ablakok = sliding_window_view(szivveres, window_shape=hankel_ablak,)
    return csuszo_ablakok.T.copy()

def mozgoatlagos_simitas(jel: np.ndarray,fs: float,ablak_mp: float = R_S_SIMITAS_MP) -> np.ndarray:
    jel = np.asarray(jel, dtype=float)
    ablakhossz = max(1,int(round(ablak_mp * fs)))
    if ablakhossz % 2 == 0:
        ablakhossz += 1
    if ablakhossz <= 1:
        return jel.copy()
    kernel = np.ones(ablakhossz, dtype=float) / ablakhossz
    return np.convolve(jel, kernel, mode="same",)

def r_s_arany_kiszamitasa(szivveres_adat: dict,fs: float,) -> dict:
    jel = np.asarray( szivveres_adat["jel"],  dtype=float,)
    r_helyi = int(szivveres_adat["r_csucs_helyi"] )
    simitott_jel = mozgoatlagos_simitas(jel=jel, fs=fs,)
    perem_mintaszam = max(1, min( int(round(0.08 * fs)), simitott_jel.size // 4,),)
    bazis_mintak = np.concatenate((simitott_jel[:perem_mintaszam], simitott_jel[-perem_mintaszam:],))
    bazisvonal = float(np.median(bazis_mintak))
    kozepelt_jel = simitott_jel - bazisvonal
    teljes_jeltartomany = float(np.ptp(kozepelt_jel))
    r_amplitudo = float(kozepelt_jel[r_helyi])
    s_ablak_kezdet = (r_helyi + int(round(S_ABLAK_KEZDET_MP * fs)) )
    s_ablak_veg = (r_helyi  + int(round(S_ABLAK_VEG_MP * fs)) + 1 )
    s_ablak_kezdet = max( 0,s_ablak_kezdet,)
    s_ablak_veg = min(kozepelt_jel.size, s_ablak_veg,)
    if s_ablak_veg - s_ablak_kezdet < 2:
        return {
            "ervenyes": False,
            "hibaok": (
                "Az S-hullám keresési ablaka "
                "nem tartalmaz elegendő mintát." ),
            "bazisvonal_mv": bazisvonal,
            "r_amplitudo_mv": r_amplitudo,
            "s_amplitudo_mv": float("nan"),
            "r_s_arany": float("nan"),
            "ertek":float("nan"),
            "s_amplitudo_arany":float("nan"),
            "teljes_jeltartomany_mv":teljes_jeltartomany,
            "r_index_helyi": r_helyi,
            "s_index_helyi": None,}
    s_ablak = kozepelt_jel[s_ablak_kezdet:s_ablak_veg]
    s_index_helyi = (s_ablak_kezdet + int(np.argmin(s_ablak)))
    s_amplitudo = float(kozepelt_jel[s_index_helyi])
    s_amplitudo_arany = float(abs(s_amplitudo) / max(teljes_jeltartomany,1e-12))
    minimalis_s_amplitudo = (MIN_S_AMPLITUDO_ARANY * teljes_jeltartomany)
    if abs(s_amplitudo) < minimalis_s_amplitudo:
        return {
            "ervenyes": False,
            "hibaok": (
                "Az érzékelt S-hullám amplitúdója "
                "túl kicsi a megbízható arányszámításhoz."),
            "bazisvonal_mv": bazisvonal,
            "r_amplitudo_mv": r_amplitudo,
            "s_amplitudo_mv": s_amplitudo,
            "r_s_arany": float("nan"),
            "ertek":float("nan"),
            "s_amplitudo_arany":s_amplitudo_arany,
            "teljes_jeltartomany_mv":teljes_jeltartomany,
            "r_index_helyi": r_helyi,
            "s_index_helyi": s_index_helyi,}

    if abs(s_amplitudo) <= 1e-12:
        return {
            "ervenyes": False,
            "hibaok": (
                "Az S-amplitúdó gyakorlatilag nulla, "
                "ezért az R/S arány nem számítható ki."),
            "bazisvonal_mv": bazisvonal,
            "r_amplitudo_mv": r_amplitudo,
            "s_amplitudo_mv": s_amplitudo,
            "r_s_arany": float("nan"),
            "ertek":float("nan"),
            "s_amplitudo_arany":s_amplitudo_arany,
            "teljes_jeltartomany_mv":teljes_jeltartomany,
            "r_index_helyi": r_helyi,
            "s_index_helyi": s_index_helyi,}
    r_s_arany = float(abs(r_amplitudo) / abs(s_amplitudo))
    return {
        "ervenyes": True,
        "hibaok": None,
        "bazisvonal_mv": bazisvonal,
        "r_amplitudo_mv": r_amplitudo,
        "s_amplitudo_mv": s_amplitudo,
        "r_s_arany": r_s_arany,
        "ertek":r_s_arany,
        "s_amplitudo_arany":s_amplitudo_arany,
        "teljes_jeltartomany_mv":teljes_jeltartomany,
        "r_index_helyi": r_helyi,
        "s_index_helyi": s_index_helyi,}

def bazisvonal_es_kozepelt_jel(szivveres_adat: dict,fs: float) -> dict:
    jel = np.asarray(szivveres_adat["jel"],dtype=float)
    simitott_jel = mozgoatlagos_simitas(jel=jel,fs=fs,ablak_mp=JELLEMZO_SIMITAS_MP)
    perem_mintaszam = max(1,min(int(round(BAZIS_PEREM_MP * fs)),simitott_jel.size // 4))
    if perem_mintaszam < 2:
        return {"ervenyes":False,"hibaok":"Nincs elegendő peremminta az alapvonal becsléséhez."}
    bal_perem_median = float(np.median(simitott_jel[:perem_mintaszam]))
    jobb_perem_median = float(np.median(simitott_jel[-perem_mintaszam:]))
    bazis_mintak = np.concatenate((simitott_jel[:perem_mintaszam],simitott_jel[-perem_mintaszam:]))
    bazisvonal = float(np.median(bazis_mintak))
    kozepelt_jel = simitott_jel - bazisvonal
    jeltartomany = float(np.ptp(kozepelt_jel))
    perem_elteres = abs(bal_perem_median - jobb_perem_median)
    aranyos_hatar = MAX_BAZIS_ELTERES_ARANY * max(jeltartomany,1e-12)
    bazis_stabil = bool(perem_elteres <= MAX_BAZIS_ELTERES_MV and perem_elteres <= aranyos_hatar)
    return {"ervenyes":True,"hibaok":None,"simitott_jel":simitott_jel,"kozepelt_jel":kozepelt_jel,"bazisvonal_mv":bazisvonal,"bal_perem_median_mv":bal_perem_median,"jobb_perem_median_mv":jobb_perem_median,"perem_elteres_mv":float(perem_elteres),"bazis_stabil":bazis_stabil,"jeltartomany_mv":jeltartomany}

def qrs_hatarok_kiszamitasa(szivveres_adat: dict,fs: float) -> dict:
    alap = bazisvonal_es_kozepelt_jel(szivveres_adat=szivveres_adat,fs=fs)
    if not alap["ervenyes"]:
        return alap
    jel = alap["kozepelt_jel"]
    r_helyi = int(szivveres_adat["r_csucs_helyi"])
    keresesi_kezdet = max(0,r_helyi - int(round(QRS_KERES_BAL_MP * fs)))
    keresesi_veg = min(jel.size,r_helyi + int(round(QRS_KERES_JOBB_MP * fs)) + 1)
    if keresesi_veg - keresesi_kezdet < max(5,int(round(MIN_QRS_SZELESSEG_MP * fs))):
        return {"ervenyes":False,"hibaok":"A QRS keresési ablaka túl rövid.","bazis_stabil":alap["bazis_stabil"]}
    helyi_szakasz = jel[keresesi_kezdet:keresesi_veg]
    dominans_index = keresesi_kezdet + int(np.argmax(np.abs(helyi_szakasz)))
    derivalt = np.gradient(jel)
    maximalis_amplitudo = float(np.max(np.abs(helyi_szakasz)))
    maximalis_derivalt = float(np.max(np.abs(derivalt[keresesi_kezdet:keresesi_veg])))
    if maximalis_amplitudo < MIN_QRS_AMPLITUDO_MV or maximalis_derivalt <= 1e-12:
        return {"ervenyes":False,"hibaok":"A QRS kitérése vagy meredeksége túl kicsi.","bazis_stabil":alap["bazis_stabil"]}
    amplitudo_hatar = QRS_AMPLITUDO_KUSZOB_ARANY * maximalis_amplitudo
    derivalt_hatar = QRS_DERIVALT_KUSZOB_ARANY * maximalis_derivalt
    csendes = (np.abs(jel) <= amplitudo_hatar) & (np.abs(derivalt) <= derivalt_hatar)
    csendes_mintak = max(2,int(round(QRS_CSEND_MIN_MP * fs)))
    qrs_kezdet = None
    for veg in range(dominans_index - 1,keresesi_kezdet + csendes_mintak - 2,-1):
        kezdet = veg - csendes_mintak + 1
        if np.all(csendes[kezdet:veg + 1]):
            qrs_kezdet = veg + 1
            break
    qrs_veg = None
    for kezdet in range(dominans_index + 1,keresesi_veg - csendes_mintak + 1):
        if np.all(csendes[kezdet:kezdet + csendes_mintak]):
            qrs_veg = kezdet - 1
            break
    if qrs_kezdet is None or qrs_veg is None or qrs_veg <= qrs_kezdet:
        return {"ervenyes":False,"hibaok":"Nem található megbízható csendes szakasz a QRS mindkét oldalán.","bazis_stabil":alap["bazis_stabil"]}
    qrs_szelesseg_mp = float((qrs_veg - qrs_kezdet + 1) / fs)
    if not MIN_QRS_SZELESSEG_MP <= qrs_szelesseg_mp <= MAX_QRS_SZELESSEG_MP:
        return {"ervenyes":False,"hibaok":f"A becsült QRS-szélesség kívül esik a megengedett tartományon: {qrs_szelesseg_mp:.3f} s.","bazis_stabil":alap["bazis_stabil"]}
    qrs_jel = jel[qrs_kezdet:qrs_veg + 1]
    qrs_amplitudo = float(np.ptp(qrs_jel))
    return {"ervenyes":True,"hibaok":None,"qrs_kezdet_index_helyi":int(qrs_kezdet),"qrs_veg_index_helyi":int(qrs_veg),"qrs_dominans_index_helyi":int(dominans_index),"qrs_szelesseg_mp":qrs_szelesseg_mp,"qrs_amplitudo_mv":qrs_amplitudo,"qrs_maximum_mv":float(np.max(qrs_jel)),"qrs_minimum_mv":float(np.min(qrs_jel)),"bazisvonal_mv":alap["bazisvonal_mv"],"perem_elteres_mv":alap["perem_elteres_mv"],"bazis_stabil":alap["bazis_stabil"],"kozepelt_jel":jel}

def amplitudo_jellemzo_kiszamitasa(szivveres_adat: dict,fs: float,qrs: dict | None = None) -> dict:
    if qrs is None:
        qrs = qrs_hatarok_kiszamitasa(szivveres_adat=szivveres_adat,fs=fs)
    if not qrs["ervenyes"]:
        return {"ervenyes":False,"ertek":float("nan"),"hibaok":qrs["hibaok"]}
    if not qrs["bazis_stabil"]:
        return {"ervenyes":False,"ertek":float("nan"),"hibaok":"Az ütés két peremén becsült alapvonal nem elég stabil.","perem_elteres_mv":qrs["perem_elteres_mv"]}
    if qrs["qrs_amplitudo_mv"] < MIN_QRS_AMPLITUDO_MV:
        return {"ervenyes":False,"ertek":float("nan"),"hibaok":"A QRS csúcstól csúcsig mért amplitúdója túl kicsi."}
    return {"ervenyes":True,"ertek":qrs["qrs_amplitudo_mv"],"hibaok":None,"qrs_amplitudo_mv":qrs["qrs_amplitudo_mv"],"qrs_maximum_mv":qrs["qrs_maximum_mv"],"qrs_minimum_mv":qrs["qrs_minimum_mv"],"bazisvonal_mv":qrs["bazisvonal_mv"],"perem_elteres_mv":qrs["perem_elteres_mv"],"bazis_stabil":True,"qrs_kezdet_index_helyi":qrs["qrs_kezdet_index_helyi"],"qrs_veg_index_helyi":qrs["qrs_veg_index_helyi"]}

def qrs_polaritas_jellemzo_kiszamitasa(szivveres_adat: dict,fs: float,qrs: dict | None = None) -> dict:
    if qrs is None:
        qrs = qrs_hatarok_kiszamitasa(szivveres_adat=szivveres_adat,fs=fs)
    if not qrs["ervenyes"]:
        return {"ervenyes":False,"ertek":float("nan"),"hibaok":qrs["hibaok"]}
    if not qrs["bazis_stabil"]:
        return {"ervenyes":False,"ertek":float("nan"),"hibaok":"Az ütés két peremén becsült alapvonal nem elég stabil."}
    pozitiv_amplitudo = max(0.0,qrs["qrs_maximum_mv"])
    negativ_amplitudo = abs(min(0.0,qrs["qrs_minimum_mv"]))
    osszeg = pozitiv_amplitudo + negativ_amplitudo
    if osszeg < MIN_QRS_AMPLITUDO_MV:
        return {"ervenyes":False,"ertek":float("nan"),"hibaok":"A QRS amplitúdója túl kicsi a polaritás meghatározásához."}
    polaritasi_index = float((pozitiv_amplitudo - negativ_amplitudo) / osszeg)
    dominans_irany = "pozitiv" if polaritasi_index > 0 else "negativ" if polaritasi_index < 0 else "kiegyenlitett"
    return {"ervenyes":True,"ertek":polaritasi_index,"hibaok":None,"polaritasi_index":polaritasi_index,"polaritasi_ero":abs(polaritasi_index),"dominans_irany":dominans_irany,"pozitiv_amplitudo_mv":pozitiv_amplitudo,"negativ_amplitudo_mv":negativ_amplitudo,"perem_elteres_mv":qrs["perem_elteres_mv"],"bazis_stabil":True}

def kombinalt_jellemzok_kiszamitasa(szivveres_adat: dict,fs: float) -> dict:
    qrs = qrs_hatarok_kiszamitasa(szivveres_adat=szivveres_adat,fs=fs)
    return {
        JELLEMZO_RS:r_s_arany_kiszamitasa(szivveres_adat=szivveres_adat,fs=fs),
        JELLEMZO_QRS_POLARITAS:qrs_polaritas_jellemzo_kiszamitasa(szivveres_adat=szivveres_adat,fs=fs,qrs=qrs),
        JELLEMZO_AMPLITUDO:amplitudo_jellemzo_kiszamitasa(szivveres_adat=szivveres_adat,fs=fs,qrs=qrs),}

def kombinalt_jellemzo_modszertan() -> dict:
    return {
        "jellemzok":list(KOMBINALT_JELLEMZOK),"simito_ablak_mp":JELLEMZO_SIMITAS_MP,"bazis_perem_mp":BAZIS_PEREM_MP,
        JELLEMZO_RS:{"nev":JELLEMZO_NEVEK[JELLEMZO_RS],"keplet":"abs(R amplitúdó) / abs(S amplitúdó)","s_ablak_kezdet_mp":S_ABLAK_KEZDET_MP,"s_ablak_veg_mp":S_ABLAK_VEG_MP,"minimum_s_amplitudo_arany":MIN_S_AMPLITUDO_ARANY,"pozitiv_jellemzo":True},
        JELLEMZO_QRS_POLARITAS:{"nev":JELLEMZO_NEVEK[JELLEMZO_QRS_POLARITAS],"keplet":"(pozitív amplitúdó - abs(negatív amplitúdó)) / (pozitív amplitúdó + abs(negatív amplitúdó))","ertektartomany":[-1.0,1.0],"alapvonal_stabilitas_ellenorzott":True,"pozitiv_jellemzo":False},
        JELLEMZO_AMPLITUDO:{"nev":JELLEMZO_NEVEK[JELLEMZO_AMPLITUDO],"keplet":"QRS maximum - QRS minimum","mertekegyseg":"mV","alapvonal_stabilitas_ellenorzott":True,"pozitiv_jellemzo":True},
        "osszefoglalas":"Minden jellemzőhöz medián, MAD, robusztus szórás, kvartilisek, mérhetőségi arány és hibaok-gyakoriság készül. Az R/S és amplitúdó logaritmikus összefoglalót is kap."}

def egyedi_hankel_alterek_keszitese(szivveresek: list[dict], fs: float,) -> tuple[list[dict], list[dict]]:
    hankel_ablak = int(round(HANKEL_ABLAK_MP * fs))
    elfogadott: list[dict] = []
    hibas: list[dict] = []
    for index, szivveres_adat in enumerate(szivveresek):
        hibaokok = szivveres_technikai_ellenorzese( szivveres_adat=szivveres_adat, fs=fs,hankel_ablak=hankel_ablak,)
        if hibaokok:
            hibas.append({
                "index": index,
                "r_csucs_globalis": szivveres_adat.get( "r_csucs_globalis"),
                "hibaokok": hibaokok,})
            continue
        H = hankel_matrix(szivveres=szivveres_adat["jel"], hankel_ablak=hankel_ablak,)
        U, szingularis_ertekek, _ = np.linalg.svd( H, full_matrices=False,)
        if U.shape[1] < ALTER_DIMENZIO:
            hibas.append({
                "index": index,
                "r_csucs_globalis": szivveres_adat["r_csucs_globalis"],
                "hibaokok": ["Az SVD nem adott elegendő dimenziót."],})
            continue
        egyedi_alter = U[:,:ALTER_DIMENZIO]
        jellemzok = kombinalt_jellemzok_kiszamitasa(szivveres_adat=szivveres_adat,fs=fs)
        elfogadott.append({
            "index": index,
            "hankel": H,
            "alter": egyedi_alter,
            "szingularis_ertekek": szingularis_ertekek,
            "r_csucs_globalis": szivveres_adat["r_csucs_globalis"],
            "kezdet": szivveres_adat["kezdet"],
            "veg": szivveres_adat["veg"],
            "hossz_minta": szivveres_adat["hossz_minta"],
            "elozo_rr_mp": szivveres_adat["elozo_rr_mp"],
            "kovetkezo_rr_mp": szivveres_adat["kovetkezo_rr_mp"],
            "jellemzok":jellemzok,
            "r_s_jellemzok":jellemzok[JELLEMZO_RS],})
    if not elfogadott:
        raise ValueError("Egyetlen technikailag megfelelő ütés sem maradt.")
    return elfogadott, hibas

def alter_tavolsag(alter_a: np.ndarray, alter_b: np.ndarray,) -> float:
    alter_a = np.asarray(alter_a, dtype=float)
    alter_b = np.asarray(alter_b, dtype=float)
    if alter_a.ndim != 2 or alter_b.ndim != 2:
        raise ValueError("Az altértávolsághoz kétdimenziós mátrixok szükségesek.")
    if alter_a.shape != alter_b.shape:
        raise ValueError(f"Az alterek mérete eltér: {alter_a.shape} és {alter_b.shape}.")
    atfedes = alter_a.T @ alter_b
    koszinuszok = np.linalg.svd(atfedes,compute_uv=False,)
    koszinuszok = np.clip(koszinuszok, 0.0, 1.0)
    szinusz_negyzetek = 1.0 - koszinuszok**2
    tavolsag = np.sqrt(np.mean(szinusz_negyzetek))
    return float(tavolsag)

def alter_tavolsagmatrix(elfogadott_alterek: list[dict],) -> np.ndarray:
    elemszam = len(elfogadott_alterek)
    if elemszam == 0:
        raise ValueError( "Nincs elfogadott altér.")
    tavolsagmatrix = np.zeros((elemszam, elemszam),dtype=float,)
    for i in range(elemszam):
        for j in range(i + 1, elemszam):
            tavolsag = alter_tavolsag(elfogadott_alterek[i]["alter"], elfogadott_alterek[j]["alter"],)
            tavolsagmatrix[i, j] = tavolsag
            tavolsagmatrix[j, i] = tavolsag
    return tavolsagmatrix

def morfologiai_kiugrok_szurese(elfogadott_alterek: list[dict],) -> tuple[list[dict],list[dict],dict]:
    elemszam = len(elfogadott_alterek)
    if elemszam < MIN_MEGMARADO_UTES:
        raise ValueError("Nincs elegendő ütés a morfológiai kiugróértékek vizsgálatához.")
    tavolsagmatrix = alter_tavolsagmatrix(elfogadott_alterek)
    median_tavolsagok = np.zeros(elemszam,dtype=float)
    for i in range(elemszam):
        tobbi_tavolsag = np.delete(tavolsagmatrix[i],i)
        median_tavolsagok[i] = float(np.median(tobbi_tavolsag))
    kozeppont = float(np.median(median_tavolsagok))
    mad = float(np.median(np.abs(median_tavolsagok - kozeppont)))
    robusztus_szoras = 1.4826 * mad
    szoras_alapu_tobblet = KIUGRO_MAD_SZORZO * robusztus_szoras
    alkalmazott_tobblet = max(MIN_KIUGRO_TOBBLET,szoras_alapu_tobblet)
    kiugro_hatar = kozeppont + alkalmazott_tobblet
    potencialis_kiugro_indexek = np.where(median_tavolsagok > kiugro_hatar)[0]
    megmentett_indexhalmaz: set[int] = set()
    megmentett_csoportok: list[dict] = []
    if potencialis_kiugro_indexek.size >= MIN_MEGMENTENDO_KIUGRO_CSOPORT:
        kiugro_tavolsagmatrix = tavolsagmatrix[np.ix_(potencialis_kiugro_indexek,potencialis_kiugro_indexek)]
        tomoritett_tavolsagok = squareform(kiugro_tavolsagmatrix,checks=False)
        kapcsolasi_matrix = linkage(tomoritett_tavolsagok,method="complete")
        kiugro_cimkek = fcluster(kapcsolasi_matrix,t=KIUGRO_CSOPORT_TAVOLSAG_KUSZOB,criterion="distance")
        for cimke in np.unique(kiugro_cimkek):
            helyi_indexek = np.where(kiugro_cimkek == cimke)[0]
            if helyi_indexek.size < MIN_MEGMENTENDO_KIUGRO_CSOPORT:
                continue
            globalis_indexek = potencialis_kiugro_indexek[helyi_indexek].astype(int)
            megmentett_indexhalmaz.update(globalis_indexek.tolist())
            csoport_tavolsagai = kiugro_tavolsagmatrix[np.ix_(helyi_indexek,helyi_indexek)]
            felso_haromszog = csoport_tavolsagai[np.triu_indices(helyi_indexek.size,k=1)]
            megmentett_csoportok.append({
                "elemszam":int(globalis_indexek.size),
                "elfogadott_indexek":globalis_indexek.tolist(),
                "eredeti_utes_indexek":[int(elfogadott_alterek[i]["index"]) for i in globalis_indexek],
                "r_csucsok_globalis":[int(elfogadott_alterek[i]["r_csucs_globalis"]) for i in globalis_indexek],
                "atlagos_belso_tavolsag":float(np.mean(felso_haromszog)),
                "maximalis_belso_tavolsag":float(np.max(felso_haromszog)),})
    torlendo_indexek = np.asarray(
        [int(i) for i in potencialis_kiugro_indexek if int(i) not in megmentett_indexhalmaz],
        dtype=int,)
    maximalis_kiugro_szam = max(1,int(np.floor(MAX_KIUGRO_ARANY * elemszam)))
    if torlendo_indexek.size > maximalis_kiugro_szam:
        sorrend = np.argsort(median_tavolsagok[torlendo_indexek])[::-1]
        torlendo_indexek = torlendo_indexek[sorrend[:maximalis_kiugro_szam]]
    torlendo_indexhalmaz = set(torlendo_indexek.tolist())
    megtartott: list[dict] = []
    kiugrok: list[dict] = []
    for i, adat in enumerate(elfogadott_alterek):
        if robusztus_szoras > 1e-12:
            robusztus_z = float((median_tavolsagok[i] - kozeppont) / robusztus_szoras)
        elif median_tavolsagok[i] > kozeppont:
            robusztus_z = float("inf")
        else:
            robusztus_z = 0.0
        if i in torlendo_indexhalmaz:
            kiugrok.append({
                "elfogadott_index_szures_elott":int(i),
                "eredeti_utes_index":int(adat["index"]),
                "r_csucs_globalis":int(adat["r_csucs_globalis"]),
                "median_tavolsag":float(median_tavolsagok[i]),
                "robusztus_z":robusztus_z,
                "kiugro_hatar":float(kiugro_hatar),})
        else:
            megtartott.append(adat)
    if len(megtartott) < MIN_MEGMARADO_UTES:
        raise ValueError(f"A műtermékszűrés után csak {len(megtartott)} ütés maradt.")
    statisztika = {
        "szures_elotti_utesek":int(elemszam),
        "potencialis_kiugrok":int(potencialis_kiugro_indexek.size),
        "megmentett_utesek":int(len(megmentett_indexhalmaz)),
        "megmentett_csoportok":megmentett_csoportok,
        "megtartott_utesek":int(len(megtartott)),
        "eltavolitott_utesek":int(len(kiugrok)),
        "median_utes_tavolsag":kozeppont,
        "mad":mad,
        "robusztus_szoras":float(robusztus_szoras),
        "alkalmazott_tobblet":float(alkalmazott_tobblet),
        "kiugro_hatar":float(kiugro_hatar),
        "median_tavolsagok":median_tavolsagok,}
    return megtartott,kiugrok,statisztika

def alterek_csoportositasa(elfogadott_alterek: list[dict],tavolsag_kuszob: float = CSOPORT_TAVOLSAG_KUSZOB,) -> tuple[np.ndarray, np.ndarray]:
    elemszam = len(elfogadott_alterek)
    if elemszam < 2:
        raise ValueError("A csoportosításhoz legalább két elfogadott ütés szükséges.")
    tavolsagmatrix = alter_tavolsagmatrix(elfogadott_alterek)
    tomoritett_tavolsagok = squareform(tavolsagmatrix, checks=False,)
    kapcsolasi_matrix = linkage(tomoritett_tavolsagok,method="average",)
    csoportcimkek = fcluster(kapcsolasi_matrix,t=tavolsag_kuszob,criterion="distance")
    return csoportcimkek, tavolsagmatrix

def kozos_referenciaalter(csoport_alterek: list[np.ndarray],alter_dimenzio: int = ALTER_DIMENZIO,) -> tuple[np.ndarray, np.ndarray]:
    if not csoport_alterek:
        raise ValueError("Üres csoportból nem készíthető referencia.")
    elso_alter = np.asarray(csoport_alterek[0], dtype=float,)
    sorok_szama = elso_alter.shape[0]
    atlagos_projektor = np.zeros((sorok_szama, sorok_szama),dtype=float)
    for alter in csoport_alterek:
        alter = np.asarray(alter, dtype=float)
        if alter.shape != elso_alter.shape:
            raise ValueError("A csoport altereinek mérete nem azonos.")
        projektor = alter @ alter.T
        atlagos_projektor += projektor
    atlagos_projektor /= len(csoport_alterek)
    sajatertekek, sajatvektorok = np.linalg.eigh(atlagos_projektor)
    sorrend = np.argsort(sajatertekek)[::-1]
    sajatertekek = sajatertekek[sorrend]
    sajatvektorok = sajatvektorok[:, sorrend]
    referenciaalter = sajatvektorok[:, :alter_dimenzio]
    return referenciaalter, sajatertekek

def robusztus_statisztikak(ertekek: np.ndarray) -> dict:
    ertekek = np.asarray(ertekek,dtype=float)
    ertekek = ertekek[np.isfinite(ertekek)]
    if ertekek.size == 0:
        return {"median":float("nan"),"mad":float("nan"),"robusztus_szoras":float("nan"),"q1":float("nan"),"q3":float("nan")}
    median = float(np.median(ertekek))
    mad = float(np.median(np.abs(ertekek - median)))
    return {"median":median,"mad":mad,"robusztus_szoras":float(1.4826 * mad),"q1":float(np.percentile(ertekek,25)),"q3":float(np.percentile(ertekek,75))}

def jellemzo_osszefoglalo_keszitese(csoport_adatok: list[dict],jellemzo_kulcs: str) -> dict:
    jellemzo_adatok = [adat["jellemzok"][jellemzo_kulcs] for adat in csoport_adatok]
    jellemzo_ertekek = np.asarray([adat["ertek"] if adat["ervenyes"] else float("nan") for adat in jellemzo_adatok],dtype=float)
    ervenyes_ertekek = jellemzo_ertekek[np.isfinite(jellemzo_ertekek)]
    hibaok_gyakorisag: dict[str,int] = {}
    for adat in jellemzo_adatok:
        if adat["ervenyes"]:
            continue
        hibaok = str(adat.get("hibaok") or "Ismeretlen jellemzőhiba")
        hibaok_gyakorisag[hibaok] = hibaok_gyakorisag.get(hibaok,0) + 1
    osszefoglalo = {"jellemzo":jellemzo_kulcs,"nev":JELLEMZO_NEVEK[jellemzo_kulcs],"ervenyes_db":int(ervenyes_ertekek.size),"hianyzo_db":int(jellemzo_ertekek.size - ervenyes_ertekek.size),"ervenyes_arany":float(ervenyes_ertekek.size / max(1,jellemzo_ertekek.size)),**robusztus_statisztikak(ervenyes_ertekek),"hibaok_gyakorisag":hibaok_gyakorisag}
    if jellemzo_kulcs in POZITIV_JELLEMZOK:
        pozitiv_ertekek = ervenyes_ertekek[ervenyes_ertekek > 0]
        log_statisztikak = robusztus_statisztikak(np.log(pozitiv_ertekek))
        osszefoglalo.update({f"log_{kulcs}":ertek for kulcs,ertek in log_statisztikak.items()})
    else:
        osszefoglalo.update({f"log_{kulcs}":float("nan") for kulcs in ("median","mad","robusztus_szoras","q1","q3")})
    minosegi_kulcs = JELLEMZO_MINOSEGI_KULCSOK[jellemzo_kulcs]
    minosegi_ertekek = np.asarray([adat.get(minosegi_kulcs,float("nan")) for adat in jellemzo_adatok if adat["ervenyes"]],dtype=float)
    osszefoglalo["minosegi_mutato"] = minosegi_kulcs
    osszefoglalo["minosegi_statisztikak"] = robusztus_statisztikak(minosegi_ertekek)
    return osszefoglalo

def kombinalt_jellemzo_osszefoglalok_keszitese(csoport_adatok: list[dict]) -> dict:
    return {kulcs:jellemzo_osszefoglalo_keszitese(csoport_adatok,jellemzo_kulcs=kulcs) for kulcs in KOMBINALT_JELLEMZOK}

def paciens_referencia_keszitese(elfogadott_alterek: list[dict], paciens_id: int,rekord_nev: str,fs: float,tavolsag_kuszob: float = CSOPORT_TAVOLSAG_KUSZOB,
    min_csoport_elemszam: int = MIN_CSOPORT_ELEMSZAM,) -> dict:
    csoportcimkek, tavolsagmatrix = alterek_csoportositasa( elfogadott_alterek=elfogadott_alterek, tavolsag_kuszob=tavolsag_kuszob,)
    egyedi_cimkek = np.unique(csoportcimkek)
    referencia_csoportok: list[dict] = []
    maganyos_utesek: list[dict] = []
    for eredeti_cimke in egyedi_cimkek:
        csoportbeli_indexek = np.where(csoportcimkek == eredeti_cimke)[0]
        if csoportbeli_indexek.size < min_csoport_elemszam:
            for elfogadott_index in csoportbeli_indexek:
                adat = elfogadott_alterek[int(elfogadott_index)]
                maganyos_utesek.append({
                    "elfogadott_index":int(elfogadott_index),
                    "eredeti_utes_index":int(adat["index"]),
                    "r_csucs_globalis":int(adat["r_csucs_globalis"]),})
            continue
        csoport_alterek = [elfogadott_alterek[int(i)]["alter"]for i in csoportbeli_indexek]
        csoport_adatok = [elfogadott_alterek[int(i)]for i in csoportbeli_indexek]
        jellemzo_osszefoglalok = kombinalt_jellemzo_osszefoglalok_keszitese(csoport_adatok=csoport_adatok)
        jellemzo_ertekek = {kulcs:np.asarray([adat["jellemzok"][kulcs]["ertek"] if adat["jellemzok"][kulcs]["ervenyes"] else float("nan") for adat in csoport_adatok],dtype=float) for kulcs in KOMBINALT_JELLEMZOK}
        jellemzo_minosegi_ertekek = {kulcs:np.asarray([adat["jellemzok"][kulcs].get(JELLEMZO_MINOSEGI_KULCSOK[kulcs],float("nan")) for adat in csoport_adatok],dtype=float) for kulcs in KOMBINALT_JELLEMZOK}
        referenciaalter, projektor_sajatertekek = (kozos_referenciaalter(csoport_alterek))
        referencia_tavolsagok = np.asarray([alter_tavolsag(elfogadott_alterek[int(i)]["alter"],referenciaalter,) for i in csoportbeli_indexek])
        eredeti_utes_indexek = [int(elfogadott_alterek[int(i)]["index"]) for i in csoportbeli_indexek]
        r_csucsok = [int(elfogadott_alterek[int(i)]["r_csucs_globalis"]) for i in csoportbeli_indexek]
        energia_aranyok = []

        for i in csoportbeli_indexek:
            szingularis_ertekek = np.asarray(elfogadott_alterek[int(i)][ "szingularis_ertekek"],dtype=float)
            energia = szingularis_ertekek**2
            teljes_energia = float(np.sum(energia))
            if teljes_energia > 0:
                megtartott_energia = float(np.sum(energia[:ALTER_DIMENZIO]) / teljes_energia )
            else:
                megtartott_energia = 0.0
            energia_aranyok.append(megtartott_energia)
        referencia_csoportok.append({
            "eredeti_cimke": int(eredeti_cimke),
            "elemszam": int(csoportbeli_indexek.size),
            "referenciaalter": referenciaalter,
            "projektor_sajatertekek": projektor_sajatertekek,
            "elfogadott_indexek": csoportbeli_indexek.astype(int).tolist(),
            "eredeti_utes_indexek": eredeti_utes_indexek,
            "r_csucsok_globalis": r_csucsok,
            "atlagos_referencia_tavolsag": float(np.mean(referencia_tavolsagok)),
            "maximalis_referencia_tavolsag": float(np.max(referencia_tavolsagok)),
            "atlagos_megtartott_energia":float(np.mean(energia_aranyok)),
            "minimalis_megtartott_energia":float(np.min(energia_aranyok)),
            "jellemzo_osszefoglalok":jellemzo_osszefoglalok,
            "jellemzo_ertekek":jellemzo_ertekek,
            "jellemzo_minosegi_ertekek":jellemzo_minosegi_ertekek,
            "r_s_osszefoglalo":jellemzo_osszefoglalok[JELLEMZO_RS],})
    referencia_csoportok.sort(key=lambda csoport: csoport["elemszam"], reverse=True, )
    for rang, csoport in enumerate(referencia_csoportok, start=1 ):
        csoport["preferencia_rang"] = rang
    if not referencia_csoportok:
        raise ValueError("Nem jött létre legalább kételemű referenciacsoport." )
    return {
        "paciens_id": int(paciens_id),
        "rekord_nev": rekord_nev,
        "vezetes": VEZETES,
        "fs": float(fs),
        "hankel_ablak_mp": HANKEL_ABLAK_MP,
        "hankel_ablak_minta":int(round(HANKEL_ABLAK_MP * fs)),
        "alter_dimenzio": ALTER_DIMENZIO,
        "referencia_tipus":REFERENCIA_FAJL_AZONOSITO,
        "jellemzok":list(KOMBINALT_JELLEMZOK),
        "jellemzo_modszertan":kombinalt_jellemzo_modszertan(),
        "csoport_tavolsag_kuszob":float(tavolsag_kuszob),
        "elfogadott_utesek_szama":len(elfogadott_alterek),
        "referencia_csoportok":referencia_csoportok,
        "maganyos_utesek":maganyos_utesek,
        "tavolsagmatrix": tavolsagmatrix,}

def json_kompatibilis(ertek):
    if isinstance(ertek,np.ndarray):
        return ertek.tolist()
    if isinstance(ertek,np.generic):
        return ertek.item()
    if isinstance(ertek,set):
        return sorted(ertek)
    raise TypeError(f"Nem alakítható JSON-ná: {type(ertek).__name__}")

def kombinalt_referencia_mentese(referencia: dict,paciens_id: int,rekord_nev: str) -> Path:
    REFERENCIA_MAPPA.mkdir(parents=True,exist_ok=True)
    fajl = REFERENCIA_MAPPA / f"patient{paciens_id:03d}_{rekord_nev}_{REFERENCIA_FAJL_AZONOSITO}_referencia.npz"
    masik_referenciak = [utvonal for utvonal in REFERENCIA_MAPPA.glob(f"patient{paciens_id:03d}_*_{REFERENCIA_FAJL_AZONOSITO}_referencia.npz") if utvonal != fajl]
    if masik_referenciak:
        raise FileExistsError(f"patient{paciens_id:03d} pácienshez másik kombinált referencia is létezik: {[utvonal.name for utvonal in masik_referenciak]}. Töröld vagy helyezd át, mert az azonosító páciensenként pontosan egy referenciát enged.")
    mentendo = {}
    for csoport in referencia["referencia_csoportok"]:
        rang = int(csoport["preferencia_rang"])
        mentendo[f"csoport_{rang}_referenciaalter"] = np.asarray(csoport["referenciaalter"],dtype=float)
        mentendo[f"csoport_{rang}_elemszam"] = np.asarray(csoport["elemszam"],dtype=int)
        mentendo[f"csoport_{rang}_projektor_sajatertekek"] = np.asarray(csoport["projektor_sajatertekek"],dtype=float)
        mentendo[f"csoport_{rang}_eredeti_utes_indexek"] = np.asarray(csoport["eredeti_utes_indexek"],dtype=int)
        mentendo[f"csoport_{rang}_atlagos_referencia_tavolsag"] = np.asarray(csoport["atlagos_referencia_tavolsag"],dtype=float)
        mentendo[f"csoport_{rang}_maximalis_referencia_tavolsag"] = np.asarray(csoport["maximalis_referencia_tavolsag"],dtype=float)
        mentendo[f"csoport_{rang}_atlagos_svd_energia"] = np.asarray(csoport["atlagos_megtartott_energia"],dtype=float)
        for jellemzo_kulcs in KOMBINALT_JELLEMZOK:
            osszefoglalo = csoport["jellemzo_osszefoglalok"][jellemzo_kulcs]
            mentendo[f"csoport_{rang}_{jellemzo_kulcs}_ertekek"] = np.asarray(csoport["jellemzo_ertekek"][jellemzo_kulcs],dtype=float)
            mentendo[f"csoport_{rang}_{jellemzo_kulcs}_minosegi_ertekek"] = np.asarray(csoport["jellemzo_minosegi_ertekek"][jellemzo_kulcs],dtype=float)
            for statisztika in ("median","mad","robusztus_szoras","q1","q3","log_median","log_mad","log_robusztus_szoras","log_q1","log_q3","ervenyes_arany"):
                mentendo[f"csoport_{rang}_{jellemzo_kulcs}_{statisztika}"] = np.asarray(osszefoglalo[statisztika],dtype=float)
            for statisztika in ("ervenyes_db","hianyzo_db"):
                mentendo[f"csoport_{rang}_{jellemzo_kulcs}_{statisztika}"] = np.asarray(osszefoglalo[statisztika],dtype=int)
            mentendo[f"csoport_{rang}_{jellemzo_kulcs}_hibaokok_json"] = np.asarray(json.dumps(osszefoglalo["hibaok_gyakorisag"],ensure_ascii=False),dtype=str)
            mentendo[f"csoport_{rang}_{jellemzo_kulcs}_minosegi_mutato"] = np.asarray(osszefoglalo["minosegi_mutato"],dtype=str)
            for statisztika,ertek in osszefoglalo["minosegi_statisztikak"].items():
                mentendo[f"csoport_{rang}_{jellemzo_kulcs}_minosegi_{statisztika}"] = np.asarray(ertek,dtype=float)
    atmeneti_fajl = fajl.with_suffix(".tmp.npz")
    np.savez_compressed(atmeneti_fajl,paciens_id=int(paciens_id),rekord_nev=rekord_nev,vezetes=referencia["vezetes"],fs=float(referencia["fs"]),hankel_ablak_mp=float(referencia["hankel_ablak_mp"]),alter_dimenzio=int(referencia["alter_dimenzio"]),referencia_tipus=REFERENCIA_FAJL_AZONOSITO,referencia_formatum_verzio=REFERENCIA_FORMATUM_VERZIO,jellemzok_json=json.dumps(list(KOMBINALT_JELLEMZOK),ensure_ascii=False),jellemzo_modszertan_json=json.dumps(referencia["jellemzo_modszertan"],ensure_ascii=False),detektalasi_minoseg_json=json.dumps(referencia.get("detektalasi_minoseg",{}),ensure_ascii=False,default=json_kompatibilis),kiugro_statisztika_json=json.dumps(referencia.get("kiugro_statisztika",{}),ensure_ascii=False,default=json_kompatibilis),morfologiai_kiugrok_json=json.dumps(referencia.get("morfologiai_kiugrok",[]),ensure_ascii=False,default=json_kompatibilis),technikailag_hibas_utesek_json=json.dumps(referencia.get("technikailag_hibas_utesek",[]),ensure_ascii=False,default=json_kompatibilis),**mentendo)
    atmeneti_fajl.replace(fajl)
    return fajl

def referencia_fajl_ellenorzese(fajl: Path) -> dict:
    fajl_minta = re.compile(r"^patient(?P<paciens>\d{3})_(?P<rekord>.+)_kombinalt_referencia\.npz$")
    egyezes = fajl_minta.match(fajl.name)
    if egyezes is None:
        raise ValueError(f"A referencia fájlneve nem illeszkedik az azonosító mintájára: {fajl.name}")
    kotelezo_statisztikak = ("median","mad","robusztus_szoras","log_median","log_mad","log_robusztus_szoras","ervenyes_arany","ervenyes_db","hianyzo_db","minosegi_median","minosegi_mad")
    with np.load(fajl,allow_pickle=False) as adat:
        kotelezo_mezok = {"paciens_id","rekord_nev","referencia_tipus","jellemzok_json","detektalasi_minoseg_json"}
        hianyzok = sorted(kotelezo_mezok.difference(adat.files))
        if hianyzok:
            raise ValueError(f"Hiányzó alapmezők: {hianyzok}")
        if int(adat["paciens_id"].item()) != int(egyezes.group("paciens")):
            raise ValueError("A fájlnév és a mentett páciensazonosító eltér.")
        if str(adat["rekord_nev"].item()) != egyezes.group("rekord"):
            raise ValueError("A fájlnév és a mentett rekordnév eltér.")
        if str(adat["referencia_tipus"].item()) != REFERENCIA_FAJL_AZONOSITO:
            raise ValueError("A referencia_tipus nem 'kombinalt'.")
        mentett_jellemzok = set(json.loads(str(adat["jellemzok_json"].item())))
        if not set(KOMBINALT_JELLEMZOK).issubset(mentett_jellemzok):
            raise ValueError(f"Hiányos jellemzőkészlet: {sorted(mentett_jellemzok)}")
        detektalasi_minoseg = json.loads(str(adat["detektalasi_minoseg_json"].item()))
        if not isinstance(detektalasi_minoseg,dict) or "median_rr_mp" not in detektalasi_minoseg:
            raise ValueError("A detektalasi_minoseg_json hiányos vagy hibás.")
        csoportszamok = sorted(int(talalat.group(1)) for kulcs in adat.files if (talalat := re.fullmatch(r"csoport_(\d+)_referenciaalter",kulcs)))
        if not csoportszamok:
            raise ValueError("A mentett fájl nem tartalmaz referenciacsoportot.")
        for sorszam in csoportszamok:
            alter = np.asarray(adat[f"csoport_{sorszam}_referenciaalter"],dtype=float)
            if alter.ndim != 2 or alter.shape[1] != ALTER_DIMENZIO or not np.all(np.isfinite(alter)):
                raise ValueError(f"Hibás referenciaaltér a(z) {sorszam}. csoportban: {alter.shape}")
            if f"csoport_{sorszam}_elemszam" not in adat.files:
                raise ValueError(f"Hiányzik a(z) {sorszam}. csoport elemszáma.")
            for jellemzo in KOMBINALT_JELLEMZOK:
                hianyzo_statisztikak = [nev for nev in kotelezo_statisztikak if f"csoport_{sorszam}_{jellemzo}_{nev}" not in adat.files]
                if hianyzo_statisztikak:
                    raise ValueError(f"Hiányzó {jellemzo} mezők a(z) {sorszam}. csoportban: {hianyzo_statisztikak}")
        return {"paciens_id":int(adat["paciens_id"].item()),"rekord_nev":str(adat["rekord_nev"].item()),"csoportok_szama":len(csoportszamok),"jellemzok":sorted(mentett_jellemzok),"formatum_verzio":str(adat["referencia_formatum_verzio"].item()) if "referencia_formatum_verzio" in adat.files else "nincs"}

def referencia_naplo_mentese(sorok: list[dict]) -> None:
    REFERENCIA_MAPPA.mkdir(parents=True,exist_ok=True)
    mezok = ("paciens","referencia_rekord","allapot","referencia_fajl","r_csucsok","detektalas_megbizhato","detektalasi_hibaokok","szivveresek","technikailag_elfogadott","morfologiai_kiugrok","referenciaba_kerult","referenciacsoportok","rs_ervenyes","qrs_polaritas_ervenyes","amplitudo_ervenyes","hiba")
    with REFERENCIA_NAPLO.open("w",encoding="utf-8-sig",newline="") as kimenet:
        iro = csv.DictWriter(kimenet,fieldnames=mezok)
        iro.writeheader()
        iro.writerows({kulcs:sor.get(kulcs,"") for kulcs in mezok} for sor in sorok)

def main() -> None:
    print(f"Feldolgozott idő rekordonként: {HOSSZ_MP:.0f} másodperc")
    print(f"Kombinált referenciajellemzők: {', '.join(JELLEMZO_NEVEK[kulcs] for kulcs in KOMBINALT_JELLEMZOK)}")
    print(f"Referenciamappa: {REFERENCIA_MAPPA}")
    hibak: list[str] = []
    naplo_sorok: list[dict] = []
    sikeres_referenciak = 0
    osszes_morfologiai_kiugro = 0
    for paciens_id in PACIENSLISTA:
        naplo = {"paciens":f"patient{paciens_id:03d}","allapot":"HIBÁS"}
        try:
            rekordlista = ptb_rekordok(paciens_id)
            if not rekordlista:
                raise ValueError("A pácienshez nem található PTB-rekord.")
            rekord_nev = rekordlista[0]
            naplo["referencia_rekord"] = rekord_nev
            print(f"\n[PÁCIENS] patient{paciens_id:03d}")
            print(f"  Referenciarekord: {rekord_nev}; tesztrekordok most nem kerülnek feldolgozásra: {rekordlista[1:]}")
            nyers_jel,fs = ekg_szamsor_ujraprobalkozassal(paciens_id,rekord_nev,KEZDO_MP,HOSSZ_MP)
            fs = float(fs); nyers_jel = np.asarray(nyers_jel,dtype=float)
            elvart_mintaszam = int(round(HOSSZ_MP * fs))
            if nyers_jel.size != elvart_mintaszam:
                raise ValueError(f"A kért {HOSSZ_MP:.1f} másodperc helyett csak {nyers_jel.size / fs:.1f} másodperc érkezett.")
            szurt_jel = butterworth_szures(nyers_jel,fs); r_csucsok = r_csucsok_keresese(szurt_jel,fs)
            detektalasi_minoseg = detektalasi_minoseg_ellenorzese(r_csucsok=r_csucsok,jel_hossza=szurt_jel.size,fs=fs)
            naplo.update({"r_csucsok":int(r_csucsok.size),"detektalas_megbizhato":bool(detektalasi_minoseg["megbizhato"]),"detektalasi_hibaokok":"; ".join(detektalasi_minoseg["hibaokok"])})
            if detektalasi_minoseg["megbizhato"]:
                print(f"  [DETEKTÁLÁS MEGBÍZHATÓ] lefedettség={100 * detektalasi_minoseg['idobeli_lefedettseg']:.1f}%, találati arány={100 * detektalasi_minoseg['talalati_arany']:.1f}%, maximális RR-arány={detektalasi_minoseg['maximalis_rr_arany']:.2f}")
            else:
                print(f"  [DETEKTÁLÁSI FIGYELMEZTETÉS] {'; '.join(detektalasi_minoseg['hibaokok'])}")
                if DETEKTALASI_HIBA_MIATT_ELUTASITAS:
                    raise ValueError("Megbízhatatlan R-csúcs-detekció: " + "; ".join(detektalasi_minoseg["hibaokok"]))
            szivveresek = szivveresek_dinamikus_kivagasa(szurt_jel,r_csucsok,fs,JOBB_ARANY)
            elfogadott_alterek_szures_elott,hibas_utesek = egyedi_hankel_alterek_keszitese(szivveresek,fs)
            if MORFOLOGIAI_KIUGRO_SZURES:
                elfogadott_alterek,morfologiai_kiugrok,kiugro_statisztika = morfologiai_kiugrok_szurese(elfogadott_alterek_szures_elott)
            else:
                elfogadott_alterek = elfogadott_alterek_szures_elott; morfologiai_kiugrok = []
                kiugro_statisztika = {"szures_elotti_utesek":len(elfogadott_alterek),"potencialis_kiugrok":0,"megmentett_utesek":0,"megmentett_csoportok":[],"megtartott_utesek":len(elfogadott_alterek),"eltavolitott_utesek":0}
            osszes_morfologiai_kiugro += len(morfologiai_kiugrok)
            referencia = paciens_referencia_keszitese(elfogadott_alterek=elfogadott_alterek,paciens_id=paciens_id,rekord_nev=rekord_nev,fs=fs)
            referencia.update({"detektalasi_minoseg":detektalasi_minoseg,"technikailag_hibas_utesek":hibas_utesek,"morfologiai_kiugrok":morfologiai_kiugrok,"kiugro_statisztika":kiugro_statisztika})
            referencia_fajl = kombinalt_referencia_mentese(referencia=referencia,paciens_id=paciens_id,rekord_nev=rekord_nev)
            ellenorzes = referencia_fajl_ellenorzese(referencia_fajl)
            sikeres_referenciak += 1
            csoportmeretek = [csoport["elemszam"] for csoport in referencia["referencia_csoportok"]]
            print(f"  [REFERENCIA KÉSZ ÉS ELLENŐRIZVE] R-csúcsok={r_csucsok.size}, ütések={len(szivveresek)}, technikailag elfogadott={len(elfogadott_alterek_szures_elott)}, morfológiai kiugrók={len(morfologiai_kiugrok)}, referenciába került={len(elfogadott_alterek)}, csoportméretek={csoportmeretek}")
            for jellemzo in KOMBINALT_JELLEMZOK:
                osszefoglalok = [csoport["jellemzo_osszefoglalok"][jellemzo] for csoport in referencia["referencia_csoportok"]]
                medianok = [adat["median"] for adat in osszefoglalok]; mad_ertekek = [adat["mad"] for adat in osszefoglalok]
                ervenyes_db = [adat["ervenyes_db"] for adat in osszefoglalok]; hianyzo_db = [adat["hianyzo_db"] for adat in osszefoglalok]
                print(f"    [{JELLEMZO_NEVEK[jellemzo]}] mediánok={[round(ertek,4) if np.isfinite(ertek) else None for ertek in medianok]}, MAD={[round(ertek,4) if np.isfinite(ertek) else None for ertek in mad_ertekek]}, érvényes={ervenyes_db}, hiányzó={hianyzo_db}")
            for csoport in kiugro_statisztika.get("megmentett_csoportok",[]):
                print(f"    [KISEBBSÉGI CSOPORT MEGTARTVA] ütések={csoport['eredeti_utes_indexek']}, elemszám={csoport['elemszam']}, maximális belső távolság={csoport['maximalis_belso_tavolsag']:.6f}")
            for kiugro in morfologiai_kiugrok:
                print(f"    [MORFOLÓGIAI KIUGRÓKÉNT KIZÁRVA] ütés #{kiugro['eredeti_utes_index']}, R-idő={kiugro['r_csucs_globalis'] / fs:.3f} s, medián távolság={kiugro['median_tavolsag']:.6f}, határ={kiugro['kiugro_hatar']:.6f}, robusztus z={kiugro['robusztus_z']:.2f}")
            naplo.update({"allapot":"SIKERES","referencia_fajl":referencia_fajl.name,"szivveresek":len(szivveresek),"technikailag_elfogadott":len(elfogadott_alterek_szures_elott),"morfologiai_kiugrok":len(morfologiai_kiugrok),"referenciaba_kerult":len(elfogadott_alterek),"referenciacsoportok":ellenorzes["csoportok_szama"],"rs_ervenyes":sum(c["jellemzo_osszefoglalok"][JELLEMZO_RS]["ervenyes_db"] for c in referencia["referencia_csoportok"]),"qrs_polaritas_ervenyes":sum(c["jellemzo_osszefoglalok"][JELLEMZO_QRS_POLARITAS]["ervenyes_db"] for c in referencia["referencia_csoportok"]),"amplitudo_ervenyes":sum(c["jellemzo_osszefoglalok"][JELLEMZO_AMPLITUDO]["ervenyes_db"] for c in referencia["referencia_csoportok"])})
            print(f"    Mentve: {referencia_fajl}")
        except Exception as hiba:
            uzenet = f"patient{paciens_id:03d}: {hiba}"
            hibak.append(uzenet)
            naplo["hiba"] = str(hiba)
            print(f"[HIBA] {uzenet}")
        naplo_sorok.append(naplo)
    referencia_naplo_mentese(naplo_sorok)
    print(f"\nSikeresen elkészített referenciák: {sikeres_referenciak}/{len(PACIENSLISTA)}")
    print(f"Összes eltávolított morfológiai kiugró ütés: {osszes_morfologiai_kiugro}")
    print(f"Generálási napló: {REFERENCIA_NAPLO}")
    if hibak:
        print("Sikertelen esetek:")
        for hiba in hibak:
            print(f"  - {hiba}")

if __name__ == "__main__":
    main()
