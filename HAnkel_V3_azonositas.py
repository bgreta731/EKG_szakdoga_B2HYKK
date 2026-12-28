from pathlib import Path
import csv
from datetime import datetime,timezone
import json
import re
import time
import unicodedata
import numpy as np
import wfdb

try:
    from fdasrsf.utility_functions import elastic_distance
except ImportError:
    elastic_distance = None
try:
    from openpyxl import Workbook
    from openpyxl.formatting.rule import CellIsRule
    from openpyxl.styles import Alignment,Font,PatternFill
    from openpyxl.utils import get_column_letter
    from openpyxl.worksheet.table import Table,TableStyleInfo
except ImportError as hiba:
    raise ImportError("Az Excel-kimenethez telepítsd az openpyxl csomagot: pip install openpyxl") from hiba
import Hankel_alap7_V2 as hankel
from fuggvenyek import ekg_szamsor_i
from Hankel_V3_otherDB import (ptb_rekordok,butterworth_szures,r_csucsok_keresese,detektalasi_minoseg_ellenorzese,szivveresek_dinamikus_kivagasa,egyedi_hankel_alterek_keszitese,morfologiai_kiugrok_szurese,alter_tavolsag)

PACIENSLISTA_EGESZSEGES = tuple(range(1, 91))
PACIENSLISTA_KARDIOMIOPATIA = ()
PACIENSLISTA_TAWARA_SZAR_BLOKK = ()
PACIENSLISTA_SZIVINFARKTUS = ()

PACIENSLISTA_BETEG = ()
PACIENSLISTA_OSSZES = PACIENSLISTA_EGESZSEGES

PACIENSLISTAK = {
    "egeszseges": PACIENSLISTA_EGESZSEGES,
    "beteg": PACIENSLISTA_BETEG,
    "szivinfarktus": PACIENSLISTA_SZIVINFARKTUS,
    "kardiomiopatia": PACIENSLISTA_KARDIOMIOPATIA,
    "tawara_szar_blokk": PACIENSLISTA_TAWARA_SZAR_BLOKK,
    "osszes": PACIENSLISTA_OSSZES,
}

AKTIV_KISERLETI_CSOPORT = "osszes"
REFERENCIA_JELOLTKOR = "aktiv"  # "aktiv": csak a kiválasztott csoport; "osszes": minden betöltött referencia

if AKTIV_KISERLETI_CSOPORT not in PACIENSLISTAK:
    raise ValueError(
        f"Ismeretlen kísérleti csoport: {AKTIV_KISERLETI_CSOPORT}. "
        f"Választható: {sorted(PACIENSLISTAK)}"
    )

PACIENSLISTA = PACIENSLISTAK[AKTIV_KISERLETI_CSOPORT]

MODELL_VERZIO = "grassmann_top4_kozos_suly_elasztikus_excel_v1"
FUTASI_AZONOSITO = f"{AKTIV_KISERLETI_CSOPORT}_{datetime.now().strftime('%Y%m%d_%H%M%S')}"
FUTAS_KEZDETE_UTC = datetime.now(timezone.utc).isoformat(timespec="seconds")

VEZETES = "ECG I filtered"
KEZDO_MP = 0.0
TESZT_HOSSZOK_MP = (20.0,)
MAX_TESZT_REKORD_PACIENSENKENT = None

JOBB_ARANY = 0.60
ALTER_DIMENZIO = 5
MORFOLOGIAI_KIUGRO_SZURES = True
DETEKTALASI_HIBA_MIATT_ELUTASITAS = False
DETEKTALASI_HIBA_MIATTI_ELUTASITAS = False

# Az R/S és a polaritás a Grassmann szerinti első négy jelöltet rangsorolja újra.
TOP_JELOLTEK_SZAMA = 4
RS_MAX_KOZOS_SULY = 0.10
POLARITAS_MAX_KOZOS_SULY = 0.005
MIN_RS_KOZOS_MEGBIZHATOSAG = 0.10
MIN_POLARITAS_KOZOS_MEGBIZHATOSAG = 0.25
MIN_RS_TAVOLSAG_KULONBSEG = 0.05
MIN_POLARITAS_TAVOLSAG_KULONBSEG = 0.05
MIN_JELLEMZO_HASZNALATI_ARANY = 0.60

# Az elasztikus illesztés kizárólag a Grassmann szerinti top 4 jelölt között fut.
# Az R-csúcs rögzített horgonypont: a QRS előtti és utáni részt külön illesztjük.
ELASZTIKUS_ILLESZTES = True
ELASZTIKUS_MAX_KOZOS_SULY = 0.5
ELASZTIKUS_ALAK_ARANY = 0.50
ELASZTIKUS_FAZIS_ARANY = 0.50
ELASZTIKUS_LAMBDA = 0.10
ELASZTIKUS_MINTASZAM = 151
ELASZTIKUS_R_ARANY = 0.40
ELASZTIKUS_TESZT_UTES_DB = 12
ELASZTIKUS_REFERENCIA_UTES_CSOPORTONKENT = 2
ELASZTIKUS_REFERENCIA_HOSSZ_MP = 20.0
MIN_ELASZTIKUS_ERVENYES_UTES_ARANY = 0.60
MIN_ELASZTIKUS_TAVOLSAG_KULONBSEG = 0.02
ELASZTIKUS_REFERENCIA_CACHE: dict[tuple[int, str], dict] = {}

# Az amplitúdó csak a már kialakult első két hely szoros állásánál használható.
AMPLITUDO_MAX_KOZOS_SULY = 0.0
AMPLITUDO_UJRARANGSOR_KUSZOB = 0.005
MIN_AMPLITUDO_KOZOS_MEGBIZHATOSAG = 0.25
MIN_AMPLITUDO_TAVOLSAG_KULONBSEG = 0.02
MAX_AMPLITUDO_TAVOLSAG = 0.80
MIN_REFERENCIA_JELLEMZO_UTES = 5

# Ezek a régi elfogadási küszöbök összehasonlítási céllal megmaradnak,
# de a rangsor javítása után újra kell validálni őket.
ABSZOLUT_ELFOGADASI_KUSZOB = 0.04
MIN_ELFOGADOTT_UTES_ARANY = 0.60
MIN_DONTESI_KULONBSEG = 0.005

ADATLETOLTES_PROBAK = 4
ADATLETOLTES_VARAKOZAS_MP = 2.0
RR_ELTERES_HATAR = 0.25
RR_ROBUSZTUS_CV_HATAR = 0.15
RR_HOSSZU_INTERVALLUM_ARANY = 1.80
RR_ROVID_INTERVALLUM_ARANY = 0.55
MORFOLOGIAI_ELTERES_HATAR = 0.10
MORFOLOGIAI_ELOENY_HATAR = 0.02
JELLEMZO_ELTERES_Z_HATAR = 2.0

JELLEMZO_SKALA_ALSO_HATAR = {
    hankel.JELLEMZO_RS: 0.10,
    hankel.JELLEMZO_QRS_POLARITAS: 0.10,
    hankel.JELLEMZO_AMPLITUDO: 0.15,
}

JELLEMZO_STABILITASI_CEL = {
    hankel.JELLEMZO_RS: 0.20,
    hankel.JELLEMZO_QRS_POLARITAS: 0.20,
    hankel.JELLEMZO_AMPLITUDO: 0.25,
}

KOMBINALT_JELLEMZOK = tuple(hankel.KOMBINALT_JELLEMZOK)

REFERENCIA_MAPPA = Path(__file__).resolve().parent / "ECGID_ref"
REFERENCIA_FAJL_MINTA = re.compile(
    r"^patient(?P<paciens>\d{3})_(?P<rekord>.+)_kombinalt_referencia\.npz$"
)

EREDMENYMAPPA = Path("azonositasi_eredmenyek_ecgiddb_kombinalt_top4_elasztikus_magyarazattal")
EREDMENY_CSV = EREDMENYMAPPA / f"azonositasi_eredmenyek_{FUTASI_AZONOSITO}.csv"
RANGSOR_CSV = EREDMENYMAPPA / f"azonositasi_rangsor_{FUTASI_AZONOSITO}.csv"
HIBAK_CSV = EREDMENYMAPPA / f"feldolgozasi_hibak_{FUTASI_AZONOSITO}.csv"
EXCEL_FAJL = EREDMENYMAPPA / f"azonositasi_elemzes_{FUTASI_AZONOSITO}.xlsx"

MODELL_BEALLITASOK = {
    "rs_max_kozos_suly": RS_MAX_KOZOS_SULY,
    "polaritas_max_kozos_suly": POLARITAS_MAX_KOZOS_SULY,
    "min_rs_kozos_megbizhatosag": MIN_RS_KOZOS_MEGBIZHATOSAG,
    "min_polaritas_kozos_megbizhatosag": MIN_POLARITAS_KOZOS_MEGBIZHATOSAG,
    "min_rs_tavolsag_kulonbseg": MIN_RS_TAVOLSAG_KULONBSEG,
    "min_polaritas_tavolsag_kulonbseg": MIN_POLARITAS_TAVOLSAG_KULONBSEG,
    "min_jellemzo_hasznalati_arany": MIN_JELLEMZO_HASZNALATI_ARANY,
    "elasztikus_illesztes": ELASZTIKUS_ILLESZTES,
    "elasztikus_max_kozos_suly": ELASZTIKUS_MAX_KOZOS_SULY,
    "elasztikus_alak_arany": ELASZTIKUS_ALAK_ARANY,
    "elasztikus_fazis_arany": ELASZTIKUS_FAZIS_ARANY,
    "elasztikus_lambda": ELASZTIKUS_LAMBDA,
    "elasztikus_mintaszam": ELASZTIKUS_MINTASZAM,
    "elasztikus_r_arany": ELASZTIKUS_R_ARANY,
    "elasztikus_teszt_utes_db": ELASZTIKUS_TESZT_UTES_DB,
    "elasztikus_referencia_utes_csoportonkent": ELASZTIKUS_REFERENCIA_UTES_CSOPORTONKENT,
    "min_elasztikus_ervenyes_utes_arany": MIN_ELASZTIKUS_ERVENYES_UTES_ARANY,
    "min_elasztikus_tavolsag_kulonbseg": MIN_ELASZTIKUS_TAVOLSAG_KULONBSEG,
    "amplitudo_max_kozos_suly": AMPLITUDO_MAX_KOZOS_SULY,
    "amplitudo_ujrarangsor_kuszob": AMPLITUDO_UJRARANGSOR_KUSZOB,
    "min_amplitudo_kozos_megbizhatosag": MIN_AMPLITUDO_KOZOS_MEGBIZHATOSAG,
    "min_amplitudo_tavolsag_kulonbseg": MIN_AMPLITUDO_TAVOLSAG_KULONBSEG,
    "abszolut_elfogadasi_kuszob": ABSZOLUT_ELFOGADASI_KUSZOB,
    "min_elfogadott_utes_arany": MIN_ELFOGADOTT_UTES_ARANY,
    "min_dontesi_kulonbseg": MIN_DONTESI_KULONBSEG,
    "rr_elteres_hatar": RR_ELTERES_HATAR,
    "rr_robusztus_cv_hatar": RR_ROBUSZTUS_CV_HATAR,
    "jellemzo_skala_also_hatar": JELLEMZO_SKALA_ALSO_HATAR,
    "jellemzo_stabilitasi_cel": JELLEMZO_STABILITASI_CEL,
}
MODELL_BEALLITASOK["top_jeloltek_szama"] = TOP_JELOLTEK_SZAMA

if min(RS_MAX_KOZOS_SULY,POLARITAS_MAX_KOZOS_SULY,ELASZTIKUS_MAX_KOZOS_SULY,AMPLITUDO_MAX_KOZOS_SULY) < 0:
    raise ValueError("A jellemzősúlyok nem lehetnek negatívak.")
if ELASZTIKUS_MINTASZAM < 21 or not 0.20 <= ELASZTIKUS_R_ARANY <= 0.80:
    raise ValueError("Az elasztikus mintaszám túl kicsi, vagy az R-horgonypont aránya érvénytelen.")
if not np.isclose(ELASZTIKUS_ALAK_ARANY + ELASZTIKUS_FAZIS_ARANY,1.0):
    raise ValueError("Az elasztikus alak- és fázisarány összege legyen 1.")

def npz_float(adat,kulcs: str,alapertek: float = float("nan")) -> float:
    return float(adat[kulcs].item()) if kulcs in adat.files else alapertek

def npz_int(adat,kulcs: str,alapertek: int = 0) -> int:
    return int(adat[kulcs].item()) if kulcs in adat.files else alapertek

def npz_json(adat,kulcs: str,alapertek=None):
    if kulcs not in adat.files:
        return {} if alapertek is None else alapertek
    try:
        return json.loads(str(adat[kulcs].item()))
    except (TypeError,ValueError,json.JSONDecodeError):
        return {} if alapertek is None else alapertek

def normalizalt_szoveg(szoveg: str) -> str:
    szoveg = unicodedata.normalize("NFKD",str(szoveg)); szoveg = "".join(c for c in szoveg if not unicodedata.combining(c))
    return re.sub(r"\s+"," ",szoveg.strip().lower())


def ekg_szamsor_ujraprobalkozassal(paciens_id: int, rekord_nev: str, kezdo_mp: float, hossz_mp: float):
    utolso_hiba = "Az ekg_szamsor() nem tudta betölteni a tesztjelet."

    for proba in range(1, ADATLETOLTES_PROBAK + 1):
        try:
            jel, fs = ekg_szamsor_i(
                sorszam=paciens_id,
                rekord_nev=rekord_nev,
                kezdo_mp=kezdo_mp,
                hossz_mp=hossz_mp,
            )

            if jel is not None and fs is not None and len(jel) > 0:
                return np.asarray(jel, dtype=float), float(fs)

            utolso_hiba = f"Üres vagy hiányzó EKG-jel: {rekord_nev}"

        except Exception as hiba:
            utolso_hiba = str(hiba)

        if proba < ADATLETOLTES_PROBAK:
            varakozas = ADATLETOLTES_VARAKOZAS_MP * proba
            print(
                f"    [ÚJRAPRÓBÁLKOZÁS] {rekord_nev}: "
                f"{proba}/{ADATLETOLTES_PROBAK}, "
                f"várakozás={varakozas:.0f} s"
            )
            time.sleep(varakozas)

    raise RuntimeError(utolso_hiba)


def rr_statisztikak(r_csucsok: np.ndarray, fs: float) -> dict:
    rr = np.diff(np.asarray(r_csucsok, dtype=float)) / float(fs)

    if rr.size == 0:
        return {
            "median_rr_mp": float("nan"),
            "rr_mad_mp": float("nan"),
            "rr_robusztus_cv": float("nan"),
            "becsult_pulzus_bpm": float("nan"),
            "min_rr_mp": float("nan"),
            "max_rr_mp": float("nan"),
            "max_rr_median_arany": float("nan"),
            "min_rr_median_arany": float("nan"),
            "szokatlan_rr_arany": float("nan"),
        }

    median = float(np.median(rr))
    mad = float(np.median(np.abs(rr - median)))
    robusztus_cv = float(1.4826 * mad / median) if median > 0 else float("nan")

    return {
        "median_rr_mp": median,
        "rr_mad_mp": mad,
        "rr_robusztus_cv": robusztus_cv,
        "becsult_pulzus_bpm": float(60.0 / median) if median > 0 else float("nan"),
        "min_rr_mp": float(np.min(rr)),
        "max_rr_mp": float(np.max(rr)),
        "max_rr_median_arany": float(np.max(rr) / median) if median > 0 else float("nan"),
        "min_rr_median_arany": float(np.min(rr) / median) if median > 0 else float("nan"),
        "szokatlan_rr_arany": float(
            np.mean(
                (rr > RR_HOSSZU_INTERVALLUM_ARANY * median)
                | (rr < RR_ROVID_INTERVALLUM_ARANY * median)
            )
        ) if median > 0 else float("nan"),
    }


def teszt_jellemzo_osszefoglalok(elfogadott_alterek: list[dict]) -> dict:
    eredmeny = {}

    for kulcs in KOMBINALT_JELLEMZOK:
        adatok = [
            utes.get("jellemzok", {}).get(kulcs, {})
            for utes in elfogadott_alterek
        ]

        ertekek = np.asarray(
            [float(adat.get("ertek", float("nan"))) for adat in adatok],
            dtype=float,
        )

        ervenyes = np.asarray(
            [
                bool(adat.get("ervenyes", False))
                and jellemzo_ertek_ervenyes(kulcs, ertek)
                for adat, ertek in zip(adatok, ertekek)
            ],
            dtype=bool,
        )

        merheto = ertekek[ervenyes]

        minosegek = np.asarray(
            [teszt_meresi_megbizhatosag(kulcs, adat) for adat in adatok],
            dtype=float,
        )

        median = float(np.median(merheto)) if merheto.size else float("nan")
        mad = (
            float(np.median(np.abs(merheto - median)))
            if merheto.size
            else float("nan")
        )

        eredmeny[kulcs] = {
            "median": median,
            "mad": mad,
            "robusztus_szoras": float(1.4826 * mad) if np.isfinite(mad) else float("nan"),
            "ervenyes_db": int(np.sum(ervenyes)),
            "hianyzo_db": int(len(adatok) - np.sum(ervenyes)),
            "ervenyes_arany": float(np.mean(ervenyes)) if adatok else 0.0,
            "minosegi_median": (
                float(np.median(minosegek[ervenyes]))
                if np.any(ervenyes)
                else 0.0
            ),
        }

    return eredmeny


def referenciak_betoltese(referencia_mappa: Path = REFERENCIA_MAPPA) -> dict[int, dict]:
    referenciak: dict[int, dict] = {}

    for fajl in sorted(referencia_mappa.glob("patient*_kombinalt_referencia.npz")):
        egyezes = REFERENCIA_FAJL_MINTA.match(fajl.name)

        if egyezes is None:
            continue

        paciens_id = int(egyezes.group("paciens"))
        rekord_nev = egyezes.group("rekord")

        with np.load(fajl, allow_pickle=False) as adat:
            if (
                "referencia_tipus" not in adat.files
                or str(adat["referencia_tipus"].item()) != "kombinalt"
            ):
                raise ValueError(f"Nem kombinált referencia: {fajl}")

            mentett_jellemzok = set(
                json.loads(str(adat["jellemzok_json"].item()))
            )

            if not set(KOMBINALT_JELLEMZOK).issubset(mentett_jellemzok):
                raise ValueError(f"Hiányos jellemzőkészlet a referenciában: {fajl}")

            referencia_detektalasi_minoseg = npz_json(
                adat, "detektalasi_minoseg_json", {}
            )

            csoportszamok = sorted(
                int(t.group(1))
                for kulcs in adat.files
                if (
                    t := re.fullmatch(
                        r"csoport_(\d+)_referenciaalter",
                        kulcs,
                    )
                )
            )

            csoportok = []

            for sorszam in csoportszamok:
                alter = np.asarray(
                    adat[f"csoport_{sorszam}_referenciaalter"],
                    dtype=float,
                )

                if (
                    alter.ndim != 2
                    or alter.shape[1] != ALTER_DIMENZIO
                    or not np.all(np.isfinite(alter))
                ):
                    raise ValueError(f"Hibás referenciaaltér: {fajl}, csoport={sorszam}")
                jellemzok = {}

                for kulcs in KOMBINALT_JELLEMZOK:
                    prefix = f"csoport_{sorszam}_{kulcs}_"
                    jellemzok[kulcs] = {
                        nev: npz_float(adat, prefix + nev)
                        for nev in ( "median", "mad","robusztus_szoras","log_median", "log_mad","log_robusztus_szoras","ervenyes_arany",)}

                    jellemzok[kulcs].update({
                        "ervenyes_db": npz_int(adat, prefix + "ervenyes_db"),
                        "hianyzo_db": npz_int(adat, prefix + "hianyzo_db"),
                        "minosegi_median": npz_float(adat, prefix + "minosegi_median"),
                        "minosegi_mad": npz_float(adat, prefix + "minosegi_mad"),})

                csoportok.append({"alter": alter, "elemszam": npz_int( adat, f"csoport_{sorszam}_elemszam"), "jellemzok": jellemzok,})
        if not csoportok:
            raise ValueError(f"Nincs referenciacsoport a fájlban: {fajl}")
        if paciens_id in referenciak:
            raise ValueError(f"Több kombinált referencia tartozik Person_{paciens_id:02d} személyhez.")

        referenciak[paciens_id] = {"rekord_nev": rekord_nev, "csoportok": csoportok, "fajl": fajl,"detektalasi_minoseg": referencia_detektalasi_minoseg,}

        merheto = {
            kulcs: sum(
                c["jellemzok"][kulcs]["ervenyes_db"] > 0
                for c in csoportok
            )
            for kulcs in KOMBINALT_JELLEMZOK}
        print(f"[REFERENCIA] Person_{paciens_id:02d}: {rekord_nev}, csoportok={len(csoportok)}, mérhető csoportok={merheto}")
    if not referenciak:
        raise ValueError(f"Nem található kombinált referencia: {referencia_mappa}")
    return referenciak

def utes_elasztikus_gorbe(szivveres_adat: dict) -> np.ndarray:
    jel = np.asarray(szivveres_adat["jel"],dtype=float); r_helyi = int(szivveres_adat["r_csucs_helyi"])
    if jel.ndim != 1 or jel.size < 10 or not 1 <= r_helyi < jel.size - 1 or not np.all(np.isfinite(jel)):
        raise ValueError("Az ütésből nem készíthető elasztikus görbe.")
    r_cel = int(round(ELASZTIKUS_R_ARANY * (ELASZTIKUS_MINTASZAM - 1)))
    bal = np.interp(np.linspace(0.0,1.0,r_cel + 1),np.linspace(0.0,1.0,r_helyi + 1),jel[:r_helyi + 1])
    jobb = np.interp(np.linspace(0.0,1.0,ELASZTIKUS_MINTASZAM - r_cel),np.linspace(0.0,1.0,jel.size - r_helyi),jel[r_helyi:])
    gorbe = np.concatenate((bal[:-1],jobb)); perem = max(2,int(round(0.05 * gorbe.size)))
    gorbe = gorbe - float(np.median(np.concatenate((gorbe[:perem],gorbe[-perem:]))))
    skala = float(np.sqrt(np.mean(gorbe**2)))
    if not np.isfinite(skala) or skala <= 1e-12:
        raise ValueError("Az ütés elasztikus görbéje túl lapos.")
    return gorbe / skala

def egyenletes_minta(adatok: list,max_db: int) -> list:
    if len(adatok) <= max_db:
        return list(adatok)
    indexek = np.unique(np.rint(np.linspace(0,len(adatok) - 1,max_db)).astype(int))
    return [adatok[int(i)] for i in indexek]

def uj_felvetel_altereinek_keszitese(paciens_id: int,rekord_nev: str,kezdo_mp: float,hossz_mp: float) -> dict:
    nyers_jel,fs = ekg_szamsor_ujraprobalkozassal(paciens_id,rekord_nev,kezdo_mp,hossz_mp)
    fs = float(fs); nyers_jel = np.asarray(nyers_jel,dtype=float); elvart_mintaszam = int(round(hossz_mp * fs))
    if nyers_jel.size != elvart_mintaszam:
        raise ValueError(f"A kért {hossz_mp:.1f} másodperc helyett {nyers_jel.size / fs:.1f} másodperc érkezett.")
    szurt_jel = butterworth_szures(nyers_jel,fs); r_csucsok = r_csucsok_keresese(szurt_jel,fs)
    detektalasi_minoseg = detektalasi_minoseg_ellenorzese(r_csucsok=r_csucsok,jel_hossza=szurt_jel.size,fs=fs)
    if not detektalasi_minoseg["megbizhato"] and DETEKTALASI_HIBA_MIATT_ELUTASITAS:
        raise ValueError("Megbízhatatlan R-csúcs-detekció: " + "; ".join(detektalasi_minoseg["hibaokok"]))
    szivveresek = szivveresek_dinamikus_kivagasa(jel=szurt_jel,r_csucsok=r_csucsok,fs=fs,jobb_arany=JOBB_ARANY)
    elfogadott_szures_elott,hibas_utesek = egyedi_hankel_alterek_keszitese(szivveresek=szivveresek,fs=fs)
    if MORFOLOGIAI_KIUGRO_SZURES:
        elfogadott,morfologiai_kiugrok,kiugro_statisztika = morfologiai_kiugrok_szurese(elfogadott_szures_elott)
    else:
        elfogadott,morfologiai_kiugrok,kiugro_statisztika = elfogadott_szures_elott,[],{"megmentett_csoportok":[],"eltavolitott_utesek":0}
    elasztikus_hibas_db = 0
    for adat in elfogadott:
        try:
            adat["elasztikus_gorbe"] = utes_elasztikus_gorbe(szivveresek[int(adat["index"])])
        except (KeyError,IndexError,TypeError,ValueError):
            adat["elasztikus_gorbe"] = None; elasztikus_hibas_db += 1
    return {"fs":fs,"r_csucsok_szama":int(r_csucsok.size),"szivveresek_szama":len(szivveresek),"elfogadott_alterek":elfogadott,"technikailag_elfogadott_utesek":len(elfogadott_szures_elott),"hibas_utesek":hibas_utesek,"morfologiai_kiugrok":morfologiai_kiugrok,"kiugro_statisztika":kiugro_statisztika,"detektalasi_minoseg":detektalasi_minoseg,"rr_statisztikak":rr_statisztikak(r_csucsok,fs),"teszt_jellemzo_osszefoglalok":teszt_jellemzo_osszefoglalok(elfogadott),"elasztikus_gorbek_szama":len(elfogadott) - elasztikus_hibas_db,"elasztikus_hibas_gorbek_szama":elasztikus_hibas_db}

def jellemzo_ertek_ervenyes(jellemzo_kulcs: str,ertek: float) -> bool:
    if not np.isfinite(ertek):
        return False
    return -1.0 <= ertek <= 1.0 if jellemzo_kulcs == hankel.JELLEMZO_QRS_POLARITAS else ertek > 0.0

def teszt_meresi_megbizhatosag(jellemzo_kulcs: str,jellemzo_adat: dict) -> float:
    if not jellemzo_adat.get("ervenyes",False) or not jellemzo_ertek_ervenyes(jellemzo_kulcs,float(jellemzo_adat.get("ertek",float("nan")))):
        return 0.0
    if jellemzo_kulcs == hankel.JELLEMZO_RS:
        s_arany = float(jellemzo_adat.get("s_amplitudo_arany",float("nan")))
        return float(np.clip((s_arany - hankel.MIN_S_AMPLITUDO_ARANY) / max(0.10 - hankel.MIN_S_AMPLITUDO_ARANY,1e-12),0.0,1.0)) if np.isfinite(s_arany) else 0.0
    if jellemzo_kulcs == hankel.JELLEMZO_AMPLITUDO:
        amplitudo = float(jellemzo_adat["ertek"]); perem_elteres = float(jellemzo_adat.get("perem_elteres_mv",float("inf")))
        megengedett = min(hankel.MAX_BAZIS_ELTERES_MV,hankel.MAX_BAZIS_ELTERES_ARANY * amplitudo)
        return float(np.clip(1.0 - perem_elteres / max(megengedett,1e-12),0.0,1.0))
    return 1.0

def referencia_megbizhatosag(jellemzo_kulcs: str,referencia: dict) -> float:
    median = float(referencia["median"])
    if referencia["ervenyes_db"] <= 0 or not jellemzo_ertek_ervenyes(jellemzo_kulcs,median):
        return 0.0
    lefedettseg = float(np.clip(referencia["ervenyes_arany"],0.0,1.0)); elemszam = min(1.0,referencia["ervenyes_db"] / MIN_REFERENCIA_JELLEMZO_UTES)
    szoras = float(referencia["log_robusztus_szoras"] if jellemzo_kulcs in (hankel.JELLEMZO_RS,hankel.JELLEMZO_AMPLITUDO) else referencia["robusztus_szoras"])
    stabilitas = 0.0 if not np.isfinite(szoras) else 1.0 / (1.0 + max(0.0,szoras) / JELLEMZO_STABILITASI_CEL[jellemzo_kulcs])
    minoseg = float(referencia["minosegi_median"])
    if jellemzo_kulcs == hankel.JELLEMZO_RS:
        minoseg = float(np.clip((minoseg - hankel.MIN_S_AMPLITUDO_ARANY) / max(0.10 - hankel.MIN_S_AMPLITUDO_ARANY,1e-12),0.0,1.0)) if np.isfinite(minoseg) else 0.0
    elif jellemzo_kulcs == hankel.JELLEMZO_AMPLITUDO:
        megengedett = min(hankel.MAX_BAZIS_ELTERES_MV,hankel.MAX_BAZIS_ELTERES_ARANY * median)
        minoseg = float(np.clip(1.0 - minoseg / max(megengedett,1e-12),0.0,1.0)) if np.isfinite(minoseg) else 0.0
    else:
        minoseg = 1.0
    return float(lefedettseg * elemszam * stabilitas * minoseg)

def jellemzo_kulonbseg_es_megbizhatosag(jellemzo_kulcs: str,teszt_adat: dict,referencia: dict) -> tuple[float,float,float]:
    teszt_ertek = float(teszt_adat.get("ertek",float("nan"))); referencia_ertek = float(referencia["median"])
    if not jellemzo_ertek_ervenyes(jellemzo_kulcs,teszt_ertek) or not jellemzo_ertek_ervenyes(jellemzo_kulcs,referencia_ertek):
        return float("nan"),float("nan"),0.0
    if jellemzo_kulcs in (hankel.JELLEMZO_RS,hankel.JELLEMZO_AMPLITUDO):
        referencia_kozep = float(referencia["log_median"])
        if not np.isfinite(referencia_kozep):
            referencia_kozep = float(np.log(referencia_ertek))
        kulonbseg = abs(float(np.log(teszt_ertek)) - referencia_kozep); referencia_szoras = float(referencia["log_robusztus_szoras"])
    else:
        kulonbseg = abs(teszt_ertek - referencia_ertek); referencia_szoras = float(referencia["robusztus_szoras"])
    megbizhatosag = teszt_meresi_megbizhatosag(jellemzo_kulcs,teszt_adat) * referencia_megbizhatosag(jellemzo_kulcs,referencia)
    return float(kulonbseg),referencia_szoras,float(megbizhatosag)

def utes_adatai_pacienstol(utes_adat: dict,referencia_csoportok: list[dict]) -> dict:
    if not referencia_csoportok:
        raise ValueError("A pácienshez nem tartozik referenciacsoport.")
    csoport_eredmenyek = []
    for sorszam,csoport in enumerate(referencia_csoportok,start=1):
        adat = {"csoport":sorszam,"grassmann":float(alter_tavolsag(utes_adat["alter"],csoport["alter"]))}
        for kulcs in KOMBINALT_JELLEMZOK:
            kulonbseg,szoras,megbizhatosag = jellemzo_kulonbseg_es_megbizhatosag(kulcs,utes_adat["jellemzok"][kulcs],csoport["jellemzok"][kulcs])
            adat[kulcs + "_kulonbseg"] = kulonbseg; adat[kulcs + "_referencia_szoras"] = szoras; adat[kulcs + "_megbizhatosag"] = megbizhatosag
        csoport_eredmenyek.append(adat)
    # Minden adat ugyanabból, a Grassmann szerint legjobb referenciacsoportból származik.
    return min(csoport_eredmenyek,key=lambda a:a["grassmann"])

def veges_median(ertekek) -> float:
    tomb = np.asarray(ertekek,dtype=float); veges = tomb[np.isfinite(tomb)]
    return float(np.median(veges)) if veges.size else float("nan")

def felvetel_paciens_adatai(elfogadott_alterek: list[dict],referencia_csoportok: list[dict]) -> dict:
    if not elfogadott_alterek:
        raise ValueError("A tesztfelvételnek nincs elfogadott ütésaltere.")
    utesek = [utes_adatai_pacienstol(adat,referencia_csoportok) for adat in elfogadott_alterek]
    grassmann = np.asarray([u["grassmann"] for u in utesek],dtype=float)
    csoportok,csoport_gyakorisag = np.unique([u["csoport"] for u in utesek],return_counts=True); dominans_csoport = int(csoportok[int(np.argmax(csoport_gyakorisag))]); dominans_referencia = referencia_csoportok[dominans_csoport - 1]
    eredmeny = {"median_grassmann_tavolsag":float(np.median(grassmann)),"atlag_grassmann_tavolsag":float(np.mean(grassmann)),"minimum_grassmann_tavolsag":float(np.min(grassmann)),"maximum_grassmann_tavolsag":float(np.max(grassmann)),"p90_grassmann_tavolsag":float(np.percentile(grassmann,90)),"grassmann_kuszobon_beluli_arany":float(np.mean(grassmann <= ABSZOLUT_ELFOGADASI_KUSZOB)),"utes_grassmann_tavolsagok":grassmann,"dominans_referencia_csoport":dominans_csoport,"dominans_referencia_csoport_arany":float(np.max(csoport_gyakorisag) / len(utesek)),"dominans_referencia_csoport_elemszam":int(dominans_referencia["elemszam"])}
    for kulcs in KOMBINALT_JELLEMZOK:
        eredmeny["median_" + kulcs + "_kulonbseg"] = veges_median([u[kulcs + "_kulonbseg"] for u in utesek])
        eredmeny["median_" + kulcs + "_referencia_szoras"] = veges_median([u[kulcs + "_referencia_szoras"] for u in utesek])
        eredmeny["median_" + kulcs + "_megbizhatosag"] = float(np.median([u[kulcs + "_megbizhatosag"] for u in utesek]))
        eredmeny[kulcs + "_hasznalt_arany"] = float(np.mean([np.isfinite(u[kulcs + "_kulonbseg"]) and u[kulcs + "_megbizhatosag"] > 0 for u in utesek]))
        referencia_jellemzo = dominans_referencia["jellemzok"][kulcs]
        for statisztika in ("median","mad","robusztus_szoras","ervenyes_arany","ervenyes_db","hianyzo_db","minosegi_median"):
            eredmeny[f"dominans_referencia_{kulcs}_{statisztika}"] = referencia_jellemzo.get(statisztika,float("nan"))
    return eredmeny

def kozos_jellemzo_adatok(elso: dict,masodik: dict,jellemzo_kulcs: str,max_suly: float,min_megbizhatosag: float,min_tavolsag_kulonbseg: float) -> dict:
    kulonbseg_nev = "median_" + jellemzo_kulcs + "_kulonbseg"; szoras_nev = "median_" + jellemzo_kulcs + "_referencia_szoras"; megb_nev = "median_" + jellemzo_kulcs + "_megbizhatosag"; arany_nev = jellemzo_kulcs + "_hasznalt_arany"
    alap = {"hasznalva":False,"ok":"","kozos_suly":0.0,"kozos_megbizhatosag":0.0,"kozos_skala":float("nan"),"elso_tavolsag":float("nan"),"masodik_tavolsag":float("nan"),"tavolsag_kulonbseg":float("nan"),"kedvezmenyezett_paciens":None}
    if min(elso[arany_nev],masodik[arany_nev]) < MIN_JELLEMZO_HASZNALATI_ARANY:
        alap["ok"] = "Az egyik jelöltnél túl kevés érvényes mérés volt."; return alap
    if not np.isfinite(elso[kulonbseg_nev]) or not np.isfinite(masodik[kulonbseg_nev]):
        alap["ok"] = "Az egyik jelöltnél nem volt mérhető a jellemző."; return alap
    kozos_megbizhatosag = float(min(elso[megb_nev],masodik[megb_nev])); alap["kozos_megbizhatosag"] = kozos_megbizhatosag
    if kozos_megbizhatosag < min_megbizhatosag:
        alap["ok"] = "A két jelölt közös megbízhatósága túl alacsony volt."; return alap
    szorasok = [v for v in (elso[szoras_nev],masodik[szoras_nev]) if np.isfinite(v)]
    kozos_skala = float(max([JELLEMZO_SKALA_ALSO_HATAR[jellemzo_kulcs],*szorasok])); alap["kozos_skala"] = kozos_skala
    z1 = elso[kulonbseg_nev] / kozos_skala; z2 = masodik[kulonbseg_nev] / kozos_skala
    tav1 = float(z1 / (1.0 + z1)); tav2 = float(z2 / (1.0 + z2)); tav_kul = float(abs(tav1 - tav2))
    alap.update({"elso_tavolsag":tav1,"masodik_tavolsag":tav2,"tavolsag_kulonbseg":tav_kul,"kedvezmenyezett_paciens":int(elso["paciens_id"] if tav1 < tav2 else masodik["paciens_id"]) if tav1 != tav2 else None})
    if tav_kul < min_tavolsag_kulonbseg:
        alap["ok"] = "A jellemző nem választotta szét eléggé a két jelöltet."; return alap
    alap.update({"hasznalva":True,"ok":"Közös skálával és azonos közös súllyal használva.","kozos_suly":float(max_suly * kozos_megbizhatosag)})
    return alap

def kozos_jellemzo_adatok_tobb_jeloltre(kiemelt_jeloltek: list[dict],osszes_jelolt: list[dict],jellemzo_kulcs: str,max_suly: float,min_megbizhatosag: float,min_tavolsag_kulonbseg: float) -> dict:
    kulonbseg_nev = "median_" + jellemzo_kulcs + "_kulonbseg"; szoras_nev = "median_" + jellemzo_kulcs + "_referencia_szoras"; megb_nev = "median_" + jellemzo_kulcs + "_megbizhatosag"; arany_nev = jellemzo_kulcs + "_hasznalt_arany"
    alap = {"hasznalva":False,"ok":"","kozos_suly":0.0,"kozos_megbizhatosag":0.0,"kozos_skala":float("nan"),"tavolsag_kulonbseg":float("nan"),"kedvezmenyezett_paciens":None,"ervenyes_top_jeloltek":0,"semleges_tavolsag":float("nan"),"jelolti_tavolsagok":{}}
    ervenyesek = [jelolt for jelolt in kiemelt_jeloltek if jelolt[arany_nev] >= MIN_JELLEMZO_HASZNALATI_ARANY and np.isfinite(jelolt[kulonbseg_nev]) and np.isfinite(jelolt[megb_nev]) and jelolt[megb_nev] >= min_megbizhatosag]
    alap["ervenyes_top_jeloltek"] = len(ervenyesek)
    if len(ervenyesek) < 2:
        alap["ok"] = "A top jelöltek közül kettőnél kevesebbnél volt megbízhatóan mérhető a jellemző."; return alap
    kozos_megbizhatosag = float(min(jelolt[megb_nev] for jelolt in ervenyesek)); alap["kozos_megbizhatosag"] = kozos_megbizhatosag
    szorasok = [float(jelolt[szoras_nev]) for jelolt in ervenyesek if np.isfinite(jelolt[szoras_nev])]
    kozos_skala = float(max([JELLEMZO_SKALA_ALSO_HATAR[jellemzo_kulcs],*szorasok])); alap["kozos_skala"] = kozos_skala
    def normalizalt_tavolsag(jelolt: dict) -> float:
        z = max(0.0,float(jelolt[kulonbseg_nev])) / kozos_skala
        return float(z / (1.0 + z))
    ervenyes_top_tavolsagok = [normalizalt_tavolsag(jelolt) for jelolt in ervenyesek]
    tavolsag_kulonbseg = float(max(ervenyes_top_tavolsagok) - min(ervenyes_top_tavolsagok)); alap["tavolsag_kulonbseg"] = tavolsag_kulonbseg
    semleges_tavolsag = float(np.median(ervenyes_top_tavolsagok)); alap["semleges_tavolsag"] = semleges_tavolsag
    for jelolt in osszes_jelolt:
        merheto = jelolt[arany_nev] >= MIN_JELLEMZO_HASZNALATI_ARANY and np.isfinite(jelolt[kulonbseg_nev]) and np.isfinite(jelolt[megb_nev]) and jelolt[megb_nev] >= min_megbizhatosag
        alap["jelolti_tavolsagok"][int(jelolt["paciens_id"])] = normalizalt_tavolsag(jelolt) if merheto else semleges_tavolsag
    kedvezmenyezett = min(ervenyesek,key=normalizalt_tavolsag)
    alap["kedvezmenyezett_paciens"] = int(kedvezmenyezett["paciens_id"])
    if tavolsag_kulonbseg < min_tavolsag_kulonbseg:
        alap["ok"] = "A jellemző nem választotta szét eléggé a top jelölteket."; return alap
    alap.update({"hasznalva":True,"ok":"A jelöltek közös skálával, közös súllyal és összehasonlítható pontszámmal szerepelnek.","kozos_suly":float(max_suly * kozos_megbizhatosag)})
    return alap

def top4_ujrarangsor(grassmann_rangsor: list[dict]) -> tuple[list[dict],dict]:
    rangsor = [dict(a) for a in grassmann_rangsor]
    top_db = min(TOP_JELOLTEK_SZAMA,len(rangsor)); top_jeloltek = rangsor[:top_db]
    for i,jelolt in enumerate(rangsor):
        jelolt.update({"top4_jelolt":i < top_db,"kombinalt_pontszam":float(jelolt["median_grassmann_tavolsag"]),"top4_pontszam":float(jelolt["median_grassmann_tavolsag"]),"rs_kozos_tavolsag":float("nan"),"polaritas_kozos_tavolsag":float("nan")})
    if top_db < 2:
        return rangsor,{"egyezesi_becsles":rangsor[0]["paciens_id"],"globalis_kombinalt_becsles":rangsor[0]["paciens_id"],"mindketto_azonosat_tamogat":False,"rs":{},"polaritas":{}}
    rs = kozos_jellemzo_adatok_tobb_jeloltre(top_jeloltek,rangsor,hankel.JELLEMZO_RS,RS_MAX_KOZOS_SULY,MIN_RS_KOZOS_MEGBIZHATOSAG,MIN_RS_TAVOLSAG_KULONBSEG)
    pol = kozos_jellemzo_adatok_tobb_jeloltre(top_jeloltek,rangsor,hankel.JELLEMZO_QRS_POLARITAS,POLARITAS_MAX_KOZOS_SULY,MIN_POLARITAS_KOZOS_MEGBIZHATOSAG,MIN_POLARITAS_TAVOLSAG_KULONBSEG)
    for jelolt in rangsor:
        paciens_id = int(jelolt["paciens_id"]); rs_tav = rs.get("jelolti_tavolsagok",{}).get(paciens_id,float("nan")); pol_tav = pol.get("jelolti_tavolsagok",{}).get(paciens_id,float("nan"))
        jelolt["rs_kozos_tavolsag"] = rs_tav; jelolt["polaritas_kozos_tavolsag"] = pol_tav
        rs_tag = rs["kozos_suly"] * rs_tav if rs.get("hasznalva",False) and np.isfinite(rs_tav) else 0.0
        pol_tag = pol["kozos_suly"] * pol_tav if pol.get("hasznalva",False) and np.isfinite(pol_tav) else 0.0
        jelolt["kombinalt_pontszam"] = float(jelolt["median_grassmann_tavolsag"] + rs_tag + pol_tag); jelolt["top4_pontszam"] = jelolt["kombinalt_pontszam"]
    globalis_rangsor = sorted(rangsor,key=lambda a:a["kombinalt_pontszam"])
    top4 = sorted(top_jeloltek,key=lambda a:a["kombinalt_pontszam"]); top4_azonositok = {int(a["paciens_id"]) for a in top_jeloltek}
    tobbi = sorted((a for a in rangsor if int(a["paciens_id"]) not in top4_azonositok),key=lambda a:a["kombinalt_pontszam"])
    mindketto_azonosat_tamogat = rs.get("hasznalva",False) and pol.get("hasznalva",False) and rs["kedvezmenyezett_paciens"] == pol["kedvezmenyezett_paciens"]
    egyezesi_becsles = rs["kedvezmenyezett_paciens"] if mindketto_azonosat_tamogat else grassmann_rangsor[0]["paciens_id"]
    return top4 + tobbi,{"egyezesi_becsles":int(egyezesi_becsles),"globalis_kombinalt_becsles":int(globalis_rangsor[0]["paciens_id"]),"mindketto_azonosat_tamogat":bool(mindketto_azonosat_tamogat),"rs":rs,"polaritas":pol}

def elasztikus_tavolsag_r_horgonnyal(gorbe_a: np.ndarray,gorbe_b: np.ndarray) -> tuple[float,float,float]:
    if elastic_distance is None:
        raise RuntimeError("Az elasztikus illesztéshez telepítsd az fdasrsf csomagot: pip install fdasrsf")
    gorbe_a = np.asarray(gorbe_a,dtype=float); gorbe_b = np.asarray(gorbe_b,dtype=float)
    if gorbe_a.shape != (ELASZTIKUS_MINTASZAM,) or gorbe_b.shape != (ELASZTIKUS_MINTASZAM,):
        raise ValueError("Az elasztikus görbék mintaszáma eltér a beállított értéktől.")
    r_index = int(round(ELASZTIKUS_R_ARANY * (ELASZTIKUS_MINTASZAM - 1)))
    bal_ido = np.linspace(0.0,1.0,r_index + 1); jobb_ido = np.linspace(0.0,1.0,ELASZTIKUS_MINTASZAM - r_index)
    bal_alak,bal_fazis = elastic_distance(gorbe_a[:r_index + 1],gorbe_b[:r_index + 1],bal_ido,method="DP2",lam=ELASZTIKUS_LAMBDA)
    jobb_alak,jobb_fazis = elastic_distance(gorbe_a[r_index:],gorbe_b[r_index:],jobb_ido,method="DP2",lam=ELASZTIKUS_LAMBDA)
    alak = float(ELASZTIKUS_R_ARANY * bal_alak + (1.0 - ELASZTIKUS_R_ARANY) * jobb_alak)
    fazis = float(ELASZTIKUS_R_ARANY * bal_fazis + (1.0 - ELASZTIKUS_R_ARANY) * jobb_fazis)
    alak_normalizalt = float(max(0.0,alak) / (1.0 + max(0.0,alak)))
    fazis_normalizalt = float(np.clip(max(0.0,fazis) / (0.5 * np.pi),0.0,1.0))
    osszesitett = float(ELASZTIKUS_ALAK_ARANY * alak_normalizalt + ELASZTIKUS_FAZIS_ARANY * fazis_normalizalt)
    return alak_normalizalt,fazis_normalizalt,osszesitett

def referencia_elasztikus_sablonok(paciens_id: int,referencia: dict) -> dict:
    cache_kulcs = (int(paciens_id),str(referencia["rekord_nev"]))
    if cache_kulcs in ELASZTIKUS_REFERENCIA_CACHE:
        return ELASZTIKUS_REFERENCIA_CACHE[cache_kulcs]
    print(f"    [ELASZTIKUS REFERENCIA] patient{paciens_id:03d}/{referencia['rekord_nev']} feldolgozása és gyorsítótárazása")
    try:
        feldolgozott = uj_felvetel_altereinek_keszitese(paciens_id,referencia["rekord_nev"],0.0,ELASZTIKUS_REFERENCIA_HOSSZ_MP)
    except Exception as hiba:
        eredmeny = {"sablonok":[],"sablonok_szama":0,"rekord_nev":referencia["rekord_nev"],"hiba":str(hiba)}
        ELASZTIKUS_REFERENCIA_CACHE[cache_kulcs] = eredmeny
        print(f"    [ELASZTIKUS REFERENCIA HIBA] patient{paciens_id:03d}: {hiba}")
        return eredmeny
    jeloltek = [adat for adat in feldolgozott["elfogadott_alterek"] if adat.get("elasztikus_gorbe") is not None]
    csoport_jeloltek = {sorszam:[] for sorszam in range(1,len(referencia["csoportok"]) + 1)}
    for adat in jeloltek:
        csoport_sorszam = 1 + int(np.argmin([alter_tavolsag(adat["alter"],csoport["alter"]) for csoport in referencia["csoportok"]]))
        csoport_jeloltek[csoport_sorszam].append(adat)
    sablonok = []
    for csoport_sorszam,csoport in enumerate(referencia["csoportok"],start=1):
        csoport_jeloltek[csoport_sorszam].sort(key=lambda adat:alter_tavolsag(adat["alter"],csoport["alter"]))
        for adat in csoport_jeloltek[csoport_sorszam][:ELASZTIKUS_REFERENCIA_UTES_CSOPORTONKENT]:
            sablonok.append({"csoport":csoport_sorszam,"utes_index":int(adat["index"]),"gorbe":adat["elasztikus_gorbe"]})
    eredmeny = {"sablonok":sablonok,"sablonok_szama":len(sablonok),"rekord_nev":referencia["rekord_nev"],"hiba":""}
    ELASZTIKUS_REFERENCIA_CACHE[cache_kulcs] = eredmeny
    print(f"    [ELASZTIKUS REFERENCIA KÉSZ] patient{paciens_id:03d}: sablonok={len(sablonok)}")
    return eredmeny

def jelolt_elasztikus_adatai(jelolt: dict,elfogadott_alterek: list[dict],referencia: dict) -> dict:
    alap = {"median_elasztikus_alak_tavolsag":float("nan"),"median_elasztikus_fazis_tavolsag":float("nan"),"median_elasztikus_osszesitett_tavolsag":float("nan"),"elasztikus_hasznalt_arany":0.0,"elasztikus_teszt_utesek":0,"elasztikus_ervenyes_utesek":0,"elasztikus_referencia_sablonok":0,"elasztikus_hiba":""}
    try:
        teszt_gorbek = [adat["elasztikus_gorbe"] for adat in elfogadott_alterek if adat.get("elasztikus_gorbe") is not None]
        teszt_gorbek = egyenletes_minta(teszt_gorbek,ELASZTIKUS_TESZT_UTES_DB); alap["elasztikus_teszt_utesek"] = len(teszt_gorbek)
        referencia_adat = referencia_elasztikus_sablonok(int(jelolt["paciens_id"]),referencia); sablonok = referencia_adat["sablonok"]
        alap["elasztikus_referencia_sablonok"] = len(sablonok)
        if not teszt_gorbek or not sablonok:
            alap["elasztikus_hiba"] = referencia_adat.get("hiba") or "Nem állt rendelkezésre tesztgörbe vagy referencia-sablongörbe."; return alap
        alakok = []; fazisok = []; osszesitettek = []
        for teszt_gorbe in teszt_gorbek:
            tavolsagok = [elasztikus_tavolsag_r_horgonnyal(teszt_gorbe,sablon["gorbe"]) for sablon in sablonok]
            alak,fazis,osszesitett = min(tavolsagok,key=lambda t:t[2])
            if np.all(np.isfinite((alak,fazis,osszesitett))):
                alakok.append(alak); fazisok.append(fazis); osszesitettek.append(osszesitett)
        alap["elasztikus_ervenyes_utesek"] = len(osszesitettek); alap["elasztikus_hasznalt_arany"] = len(osszesitettek) / max(1,len(teszt_gorbek))
        if osszesitettek:
            alap.update({"median_elasztikus_alak_tavolsag":float(np.median(alakok)),"median_elasztikus_fazis_tavolsag":float(np.median(fazisok)),"median_elasztikus_osszesitett_tavolsag":float(np.median(osszesitettek))})
    except Exception as hiba:
        alap["elasztikus_hiba"] = str(hiba)
    return alap

def elasztikus_top4_ujrarangsor(top4_rangsor: list[dict],elfogadott_alterek: list[dict],referenciak: dict[int,dict]) -> tuple[list[dict],dict]:
    rangsor = [dict(a) for a in top4_rangsor]
    meta = {"hasznalva":False,"ok":"Az elasztikus illesztés nem volt használható.","kozos_suly":0.0,"kozos_megbizhatosag":0.0,"tavolsag_kulonbseg":float("nan"),"kedvezmenyezett_paciens":None,"ervenyes_top_jeloltek":0,"hibak":{}}
    for jelolt in rangsor:
        jelolt.update({"elasztikus_pontszam":float(jelolt["kombinalt_pontszam"]),"median_elasztikus_alak_tavolsag":float("nan"),"median_elasztikus_fazis_tavolsag":float("nan"),"median_elasztikus_osszesitett_tavolsag":float("nan"),"elasztikus_hasznalt_arany":0.0,"elasztikus_teszt_utesek":0,"elasztikus_ervenyes_utesek":0,"elasztikus_referencia_sablonok":0,"elasztikus_hiba":""})
    if not ELASZTIKUS_ILLESZTES or ELASZTIKUS_MAX_KOZOS_SULY <= 0:
        meta["ok"] = "Az elasztikus illesztés ebben a kísérletben ki van kapcsolva."; return rangsor,meta
    top_jeloltek = [jelolt for jelolt in rangsor if jelolt["top4_jelolt"]]
    for jelolt in top_jeloltek:
        adat = jelolt_elasztikus_adatai(jelolt,elfogadott_alterek,referenciak[int(jelolt["paciens_id"])]); jelolt.update(adat)
        if adat["elasztikus_hiba"]:
            meta["hibak"][int(jelolt["paciens_id"])] = adat["elasztikus_hiba"]
    ervenyesek = [jelolt for jelolt in top_jeloltek if jelolt["elasztikus_hasznalt_arany"] >= MIN_ELASZTIKUS_ERVENYES_UTES_ARANY and np.isfinite(jelolt["median_elasztikus_osszesitett_tavolsag"])]
    meta["ervenyes_top_jeloltek"] = len(ervenyesek)
    if len(ervenyesek) < 2:
        meta["ok"] = "A top–4 jelöltek közül kettőnél kevesebbnél készült megbízható elasztikus összehasonlítás."; return rangsor,meta
    tavolsagok = [float(jelolt["median_elasztikus_osszesitett_tavolsag"]) for jelolt in ervenyesek]
    tavolsag_kulonbseg = float(max(tavolsagok) - min(tavolsagok)); kozos_megbizhatosag = float(min(jelolt["elasztikus_hasznalt_arany"] for jelolt in ervenyesek))
    kedvezmenyezett = min(ervenyesek,key=lambda a:a["median_elasztikus_osszesitett_tavolsag"]); semleges_tavolsag = float(np.median(tavolsagok))
    meta.update({"kozos_megbizhatosag":kozos_megbizhatosag,"tavolsag_kulonbseg":tavolsag_kulonbseg,"kedvezmenyezett_paciens":int(kedvezmenyezett["paciens_id"]),"semleges_tavolsag":semleges_tavolsag})
    if tavolsag_kulonbseg < MIN_ELASZTIKUS_TAVOLSAG_KULONBSEG:
        meta["ok"] = "Az elasztikus távolság nem választotta szét eléggé a top–4 jelölteket."; return rangsor,meta
    suly = float(ELASZTIKUS_MAX_KOZOS_SULY * kozos_megbizhatosag)
    ervenyes_azonositok = {int(jelolt["paciens_id"]) for jelolt in ervenyesek}
    for jelolt in top_jeloltek:
        tavolsag = float(jelolt["median_elasztikus_osszesitett_tavolsag"])
        if int(jelolt["paciens_id"]) not in ervenyes_azonositok:
            tavolsag = semleges_tavolsag
        jelolt["elasztikus_pontszam"] = float(jelolt["kombinalt_pontszam"] + suly * tavolsag)
    top_azonositok = {int(a["paciens_id"]) for a in top_jeloltek}; top_uj = sorted(top_jeloltek,key=lambda a:a["elasztikus_pontszam"])
    tobbi = [jelolt for jelolt in rangsor if int(jelolt["paciens_id"]) not in top_azonositok]
    meta.update({"hasznalva":True,"ok":"Az R-horgonypontos elasztikus alak- és fázistávolság közös súllyal újrarangsorolta a top–4 jelöltet.","kozos_suly":suly})
    return top_uj + tobbi,meta

def teszt_amplitudo_stabilitasa(elfogadott_alterek: list[dict]) -> dict:
    adatok = [a["jellemzok"][hankel.JELLEMZO_AMPLITUDO] for a in elfogadott_alterek]
    ertekek = np.asarray([float(a["ertek"]) for a in adatok if a.get("ervenyes",False) and jellemzo_ertek_ervenyes(hankel.JELLEMZO_AMPLITUDO,float(a.get("ertek",float("nan"))))],dtype=float)
    ervenyes_arany = float(ertekek.size / max(1,len(adatok)))
    if ertekek.size == 0:
        return {"megbizhatosag":0.0,"ervenyes_arany":0.0,"log_robusztus_szoras":float("nan")}
    log_ertekek = np.log(ertekek); log_median = float(np.median(log_ertekek)); log_robusztus_szoras = float(1.4826 * np.median(np.abs(log_ertekek - log_median)))
    stabilitas = 1.0 / (1.0 + log_robusztus_szoras / JELLEMZO_STABILITASI_CEL[hankel.JELLEMZO_AMPLITUDO])
    return {"megbizhatosag":float(ervenyes_arany * stabilitas),"ervenyes_arany":ervenyes_arany,"log_robusztus_szoras":log_robusztus_szoras}

def amplitudo_ujrarangsor(top4_rangsor: list[dict],elfogadott_alterek: list[dict]) -> tuple[list[dict],dict]:
    rangsor = [dict(a) for a in top4_rangsor]
    for a in rangsor:
        a["vegso_pontszam"] = a.get("elasztikus_pontszam",a["kombinalt_pontszam"]); a["amplitudo_kozos_tavolsag"] = float("nan")
    amp_teszt = teszt_amplitudo_stabilitasa(elfogadott_alterek)
    meta = {"hasznalva":False,"ok":"Az amplitúdó nem volt szükséges.","kozos_suly":0.0,"elso_kulonbseg":float("nan"),**amp_teszt}
    if AMPLITUDO_MAX_KOZOS_SULY <= 0:
        meta["ok"] = "Az amplitúdó ebben a kísérletben ki van kapcsolva."; return rangsor,meta
    if len(rangsor) < 2:
        return rangsor,meta
    elso_kulonbseg = float(rangsor[1]["elasztikus_pontszam"] - rangsor[0]["elasztikus_pontszam"]); meta["elso_kulonbseg"] = elso_kulonbseg
    if elso_kulonbseg > AMPLITUDO_UJRARANGSOR_KUSZOB:
        meta["ok"] = "Az elasztikus lépcső utáni első két hely különbsége elég nagy volt."; return rangsor,meta
    amp = kozos_jellemzo_adatok(rangsor[0],rangsor[1],hankel.JELLEMZO_AMPLITUDO,AMPLITUDO_MAX_KOZOS_SULY,MIN_AMPLITUDO_KOZOS_MEGBIZHATOSAG,MIN_AMPLITUDO_TAVOLSAG_KULONBSEG)
    meta.update({"kozos_megbizhatosag":amp["kozos_megbizhatosag"],"kozos_skala":amp["kozos_skala"],"tavolsag_kulonbseg":amp["tavolsag_kulonbseg"]})
    if not amp["hasznalva"]:
        meta["ok"] = amp["ok"]; return rangsor,meta
    if min(amp["elso_tavolsag"],amp["masodik_tavolsag"]) > MAX_AMPLITUDO_TAVOLSAG:
        meta["ok"] = "Az amplitúdó mindkét jelölttől szélsőségesen eltért."; return rangsor,meta
    suly = float(amp["kozos_suly"] * amp_teszt["megbizhatosag"])
    for jelolt,tav in ((rangsor[0],amp["elso_tavolsag"]),(rangsor[1],amp["masodik_tavolsag"])):
        jelolt["amplitudo_kozos_tavolsag"] = tav; jelolt["vegso_pontszam"] = float(jelolt["elasztikus_pontszam"] + suly * tav)
    rangsor[:2] = sorted(rangsor[:2],key=lambda a:a["vegso_pontszam"])
    meta.update({"hasznalva":True,"ok":"Az amplitúdó az elasztikus lépcső utáni első két jelöltet közös súllyal újrarangsorolta.","kozos_suly":suly,"kedvezmenyezett_paciens":amp["kedvezmenyezett_paciens"]})
    return rangsor,meta

def felvetel_azonositasa(elfogadott_alterek: list[dict],referenciak: dict[int,dict]) -> dict:
    pontszamok = [{"paciens_id":int(paciens_id),**felvetel_paciens_adatai(elfogadott_alterek,referencia["csoportok"])} for paciens_id,referencia in referenciak.items()]
    grassmann_rangsor = sorted(pontszamok,key=lambda a:a["median_grassmann_tavolsag"])
    top4_rangsor,top4_meta = top4_ujrarangsor(grassmann_rangsor); elasztikus_rangsor,elasztikus_meta = elasztikus_top4_ujrarangsor(top4_rangsor,elfogadott_alterek,referenciak); vegso_rangsor,amplitudo_meta = amplitudo_ujrarangsor(elasztikus_rangsor,elfogadott_alterek)
    grassmann_hely = {a["paciens_id"]:i for i,a in enumerate(grassmann_rangsor,start=1)}; top4_hely = {a["paciens_id"]:i for i,a in enumerate(top4_rangsor,start=1)}; elasztikus_hely = {a["paciens_id"]:i for i,a in enumerate(elasztikus_rangsor,start=1)}
    globalis_kombinalt_hely = {a["paciens_id"]:i for i,a in enumerate(sorted(top4_rangsor,key=lambda a:a["kombinalt_pontszam"]),start=1)}
    for vegso_hely,adat in enumerate(vegso_rangsor,start=1):
        adat["grassmann_helyezes"] = grassmann_hely[adat["paciens_id"]]; adat["top4_helyezes"] = top4_hely[adat["paciens_id"]]; adat["elasztikus_helyezes"] = elasztikus_hely[adat["paciens_id"]]; adat["globalis_kombinalt_helyezes"] = globalis_kombinalt_hely[adat["paciens_id"]]; adat["vegso_helyezes"] = vegso_hely
    legjobb = vegso_rangsor[0]; masodik = vegso_rangsor[1] if len(vegso_rangsor) > 1 else None
    kulonbseg = float(masodik["vegso_pontszam"] - legjobb["vegso_pontszam"]) if masodik is not None else float("nan")
    abszolut_teljesul = legjobb["median_grassmann_tavolsag"] <= ABSZOLUT_ELFOGADASI_KUSZOB
    utes_arany_teljesul = legjobb["grassmann_kuszobon_beluli_arany"] >= MIN_ELFOGADOTT_UTES_ARANY
    kulonbseg_teljesul = not np.isfinite(kulonbseg) or kulonbseg >= MIN_DONTESI_KULONBSEG
    return {"becsult_paciens_id":legjobb["paciens_id"],"grassmann_becsles":grassmann_rangsor[0]["paciens_id"],"egyezesi_becsles":top4_meta["egyezesi_becsles"],"top4_becsles":top4_rangsor[0]["paciens_id"],"elasztikus_becsles":elasztikus_rangsor[0]["paciens_id"],"globalis_kombinalt_becsles":top4_meta["globalis_kombinalt_becsles"],"elfogadva":bool(abszolut_teljesul and utes_arany_teljesul and kulonbseg_teljesul),"legjobb":legjobb,"masodik":masodik,"dontesi_kulonbseg":kulonbseg,"top4":top4_meta,"elasztikus":elasztikus_meta,"amplitudo":amplitudo_meta,"rangsor":vegso_rangsor}

def jellemzo_sajat_z(adat: dict,jellemzo_kulcs: str) -> float:
    kulonbseg = float(adat.get("median_" + jellemzo_kulcs + "_kulonbseg",float("nan")))
    szoras = float(adat.get("median_" + jellemzo_kulcs + "_referencia_szoras",float("nan")))
    if not np.isfinite(kulonbseg):
        return float("nan")
    skala = max(JELLEMZO_SKALA_ALSO_HATAR[jellemzo_kulcs],szoras if np.isfinite(szoras) else 0.0)
    return float(kulonbseg / skala)

def felismeresi_magyarazat(valodi_paciens_id: int,feldolgozott: dict,azonositas: dict,referenciak: dict[int,dict]) -> dict:
    valodi_hely,valodi = helyezes_es_adat(azonositas["rangsor"],valodi_paciens_id); legjobb = azonositas["legjobb"]
    helyes = azonositas["becsult_paciens_id"] == valodi_paciens_id; elfogadva = azonositas["elfogadva"]
    if helyes and elfogadva:
        eset = "HELYES_ES_ELFOGADOTT"
    elif helyes:
        eset = "HELYES_DE_BIZONYTALANKENT_ELUTASITOTT"
    elif not feldolgozott["detektalasi_minoseg"]["megbizhato"]:
        eset = "TEVES_GYANUS_R_CSUC_DETEKTALASSAL"
    elif valodi["grassmann_helyezes"] <= TOP_JELOLTEK_SZAMA and azonositas["top4_becsles"] == valodi_paciens_id and azonositas["elasztikus_becsles"] != valodi_paciens_id:
        eset = "TEVES_AZ_ELASZTIKUS_UJRARANGSORBAN"
    elif valodi["grassmann_helyezes"] <= TOP_JELOLTEK_SZAMA:
        eset = "TEVES_A_TOP4_UJRARANGSORBAN"
    else:
        eset = "TEVES_A_VALODI_SZEMELY_TOP4_N_KIVUL"
    kodok: list[str] = []; okok: list[str] = []; jelzesek: list[str] = []
    detektalas = feldolgozott["detektalasi_minoseg"]
    if not detektalas["megbizhato"]:
        kodok.append("DETEKTALASI_MINOSEG_PROBLEMA"); jelzesek.append("Az R-csúcs-detekció gyanús: " + "; ".join(detektalas["hibaokok"]))
        if not helyes:
            okok.append("A hiányos vagy szabálytalan R-csúcs-detekció torzíthatta az ütéskivágást és az összehasonlítást.")
    technikai_db = len(feldolgozott["hibas_utesek"]); kiugro_db = len(feldolgozott["morfologiai_kiugrok"]); alap_db = max(1,feldolgozott["technikailag_elfogadott_utesek"]); kiugro_arany = kiugro_db / alap_db
    if technikai_db:
        kodok.append("TECHNIKAILAG_HIBAS_UTESEK"); jelzesek.append(f"{technikai_db} ütés technikai okból nem volt felhasználható.")
    if kiugro_db:
        kodok.append("MORFOLOGIAI_KIUGRO_UTESEK"); jelzesek.append(f"{kiugro_db} morfológiai kiugró ütés volt ({100 * kiugro_arany:.1f}%).")
        if not helyes:
            okok.append("A felvétel ismétlődő morfológiája kevésbé volt egységes; a kiugró ütések minőségi kockázatot jeleznek.")
    rr = feldolgozott["rr_statisztikak"]
    if np.isfinite(rr["rr_robusztus_cv"]) and rr["rr_robusztus_cv"] > RR_ROBUSZTUS_CV_HATAR:
        kodok.append("RR_VALTOZEKONYSAG"); jelzesek.append(f"Az RR-idők változékonysága nagyobb volt a beállított határnál (robusztus CV={rr['rr_robusztus_cv']:.3f}).")
        if not helyes:
            okok.append("Az ingadozó RR-idők miatt az RR-arányos ütésablakok alakja és tartalma változhatott.")
    if np.isfinite(rr["max_rr_median_arany"]) and rr["max_rr_median_arany"] > RR_HOSSZU_INTERVALLUM_ARANY:
        kodok.append("HOSSZU_RR_INTERVALLUM"); jelzesek.append(f"A leghosszabb RR a medián {rr['max_rr_median_arany']:.2f}-szerese volt; ez lehet ritmuseltérés vagy kihagyott detektálás.")
    if np.isfinite(rr["min_rr_median_arany"]) and rr["min_rr_median_arany"] < RR_ROVID_INTERVALLUM_ARANY:
        kodok.append("ROVID_RR_INTERVALLUM"); jelzesek.append(f"A legrövidebb RR a medián {rr['min_rr_median_arany']:.2f}-szerese volt; ez lehet korai ütés vagy téves detektálás.")
    referencia_rr = float(referenciak[valodi_paciens_id].get("detektalasi_minoseg",{}).get("median_rr_mp",float("nan")))
    rr_relativ_elteres = float(abs(rr["median_rr_mp"] / referencia_rr - 1.0)) if np.isfinite(referencia_rr) and referencia_rr > 0 and np.isfinite(rr["median_rr_mp"]) else float("nan")
    if np.isfinite(rr_relativ_elteres) and rr_relativ_elteres > RR_ELTERES_HATAR:
        kodok.append("REFERENCIATOL_ELTERO_RR"); jelzesek.append(f"A medián RR {100 * rr_relativ_elteres:.1f}%-kal tért el a saját referenciarekordtól.")
        if not helyes:
            okok.append("A tesztfelvétel szívfrekvenciája jelentősen eltért a referenciafelvételétől.")
    valodi_grassmann = float(valodi["median_grassmann_tavolsag"]); legjobb_grassmann = float(legjobb["median_grassmann_tavolsag"]); morfologiai_hatrany = float(valodi_grassmann - legjobb_grassmann)
    if valodi_grassmann > MORFOLOGIAI_ELTERES_HATAR:
        kodok.append("EROS_SAJAT_MORFOLOGIAI_ELTERES"); jelzesek.append(f"A felvétel Grassmann-távolsága a saját referenciától nagy ({valodi_grassmann:.4f}).")
        if not helyes:
            okok.append("Az EKG-ütések Hankel–SVD alakja erősen eltért a személy saját referenciaalakjától.")
    elif not helyes and morfologiai_hatrany > MORFOLOGIAI_ELOENY_HATAR:
        kodok.append("IDEGEN_REFERENCIA_MORFOLOGIAILAG_KOZELEBB"); okok.append(f"A nyertes referencia morfológiai távolsága {morfologiai_hatrany:.4f}-gyel kisebb volt a saját referencia távolságánál.")
    if not helyes:
        grassmann_hely = int(valodi["grassmann_helyezes"])
        if grassmann_hely <= TOP_JELOLTEK_SZAMA:
            if azonositas["top4_becsles"] == valodi_paciens_id and azonositas["elasztikus_becsles"] != valodi_paciens_id:
                kodok.append("ELASZTIKUS_UJRARANGSOR_ELRONTOTTA"); okok.append("A közös R/S–polaritás pontszám még a valódi személyt tette elsőre, de az elasztikus alak- és fázistávolság megváltoztatta a döntést.")
            elif azonositas["elasztikus"]["hasznalva"] and azonositas["elasztikus_becsles"] != valodi_paciens_id:
                kodok.append("ELASZTIKUS_UJRARANGSOR_NEM_VALASZTOTTA_A_VALODIT"); okok.append(f"A valódi személy a Grassmann-rangsor {grassmann_hely}. helyéről bekerült a top–4-be, de az R/S, polaritás és elasztikus távolság együttes pontszáma alapján sem lett első.")
            else:
                kodok.append("TOP4_UJRARANGSOR_NEM_VALASZTOTTA_A_VALODIT"); okok.append(f"A valódi személy a Grassmann-rangsor {grassmann_hely}. helyéről bekerült a top–4 újrapontozásba, de a közös R/S–polaritás pontszám alapján sem lett első.")
        else:
            kodok.append("VALODI_SZEMELY_TOP4_N_KIVUL"); okok.append(f"A valódi személy csak a Grassmann-rangsor {grassmann_hely}. helyére került, ezért a top–4 újrarangsorolás már nem választhatta ki.")
    if azonositas["elasztikus"]["hasznalva"] and np.isfinite(valodi.get("median_elasztikus_osszesitett_tavolsag",float("nan"))):
        jelzesek.append(f"A saját referencia összesített elasztikus távolsága {valodi['median_elasztikus_osszesitett_tavolsag']:.4f} volt (alak={valodi['median_elasztikus_alak_tavolsag']:.4f}, fázis={valodi['median_elasztikus_fazis_tavolsag']:.4f}).")
    if azonositas["dontesi_kulonbseg"] < MIN_DONTESI_KULONBSEG:
        kodok.append("KIS_DONTESI_KULONBSEG"); jelzesek.append(f"Az első két jelölt pontszámkülönbsége csak {azonositas['dontesi_kulonbseg']:.6f} volt.")
        if not helyes:
            okok.append("Az első két jelölt közötti döntés nem volt elég határozott.")
    if legjobb["grassmann_kuszobon_beluli_arany"] < MIN_ELFOGADOTT_UTES_ARANY:
        kodok.append("ALACSONY_UTES_EGYEZES"); jelzesek.append(f"Az ütéseknek csak {100 * legjobb['grassmann_kuszobon_beluli_arany']:.1f}%-a volt a Grassmann-küszöbön belül.")
    jellemzo_z = {}
    for kulcs,nev in ((hankel.JELLEMZO_RS,"R/S arány"),(hankel.JELLEMZO_QRS_POLARITAS,"QRS-polaritás"),(hankel.JELLEMZO_AMPLITUDO,"amplitúdó")):
        z = jellemzo_sajat_z(valodi,kulcs); jellemzo_z[kulcs] = z
        if np.isfinite(z) and z > JELLEMZO_ELTERES_Z_HATAR:
            kodok.append("SAJAT_" + kulcs.upper() + "_ELTERES"); jelzesek.append(f"A {nev} a saját referenciától {z:.2f} robusztus skálaegységnyire tért el.")
            if not helyes:
                okok.append(f"A {nev} nem volt összhangban a személy referenciaértékével.")
    if not okok and not helyes:
        okok.append("A rendelkezésre álló mutatók alapján nincs egyetlen domináns ok; több kisebb eltérés együttesen változtatta meg a rangsort.")
    return {"azonositasi_eset":eset,"magyarázati_kódok":" | ".join(dict.fromkeys(kodok)),"fel_nem_ismeres_okai":" | ".join(dict.fromkeys(okok)) if not helyes else "","minosegi_es_morfológiai_jelzesek":" | ".join(dict.fromkeys(jelzesek)),"orvosi_ertelemzes_korlata":"Kutatási célú eltérésjelzés; nem diagnózis és nem helyettesít klinikai értékelést.","valodi_referencia_grassmann_tavolsag":valodi_grassmann,"nyertes_referencia_grassmann_tavolsag":legjobb_grassmann,"valodi_morfologiai_hatrany":morfologiai_hatrany,"valodi_rs_elteres_z":jellemzo_z[hankel.JELLEMZO_RS],"valodi_polaritas_elteres_z":jellemzo_z[hankel.JELLEMZO_QRS_POLARITAS],"valodi_amplitudo_elteres_z":jellemzo_z[hankel.JELLEMZO_AMPLITUDO],"valodi_elasztikus_alak_tavolsag":valodi.get("median_elasztikus_alak_tavolsag",float("nan")),"valodi_elasztikus_fazis_tavolsag":valodi.get("median_elasztikus_fazis_tavolsag",float("nan")),"valodi_elasztikus_osszesitett_tavolsag":valodi.get("median_elasztikus_osszesitett_tavolsag",float("nan")),"nyertes_elasztikus_osszesitett_tavolsag":legjobb.get("median_elasztikus_osszesitett_tavolsag",float("nan")),"referencia_median_rr_mp":referencia_rr,"rr_relativ_elteres_referenciahoz":rr_relativ_elteres,"morfologiai_kiugro_arany":kiugro_arany}

def helyezes_es_adat(rangsor: list[dict],paciens_id: int) -> tuple[int | None,dict | None]:
    return next(((i,a) for i,a in enumerate(rangsor,start=1) if a["paciens_id"] == paciens_id),(None,None))

def valtozas_cimke(regi_helyes: bool,uj_helyes: bool) -> str:
    if not regi_helyes and uj_helyes:
        return "javult"
    if regi_helyes and not uj_helyes:
        return "romlott"
    return "valtozatlan_helyes" if uj_helyes else "valtozatlan_hibas"

def biztonsagi_kategoria(helyes: bool,elfogadva: bool) -> str:
    if helyes and elfogadva:
        return "Helyes és elfogadott"
    if helyes:
        return "Helyes, de bizonytalanként elutasított"
    if elfogadva:
        return "Tévesen elfogadott – kritikus hiba"
    return "Téves és elutasított"

MAGYARAZATI_JELZOK = {
    "jelzo_detektalasi_minoseg":"DETEKTALASI_MINOSEG_PROBLEMA","jelzo_technikailag_hibas_utes":"TECHNIKAILAG_HIBAS_UTESEK",
    "jelzo_morfologiai_kiugro":"MORFOLOGIAI_KIUGRO_UTESEK","jelzo_rr_valtozekonysag":"RR_VALTOZEKONYSAG",
    "jelzo_hosszu_rr":"HOSSZU_RR_INTERVALLUM","jelzo_rovid_rr":"ROVID_RR_INTERVALLUM",
    "jelzo_referencia_rr_elteres":"REFERENCIATOL_ELTERO_RR","jelzo_sajat_morfologiai_elteres":"EROS_SAJAT_MORFOLOGIAI_ELTERES",
    "jelzo_idegen_morfologiailag_kozelebb":"IDEGEN_REFERENCIA_MORFOLOGIAILAG_KOZELEBB","jelzo_top4_ujrarangsor_hibas":"TOP4_UJRARANGSOR_NEM_VALASZTOTTA_A_VALODIT","jelzo_valodi_top4_n_kivul":"VALODI_SZEMELY_TOP4_N_KIVUL",
    "jelzo_elasztikus_nem_valasztotta_valodit":"ELASZTIKUS_UJRARANGSOR_NEM_VALASZTOTTA_A_VALODIT","jelzo_elasztikus_elrontotta":"ELASZTIKUS_UJRARANGSOR_ELRONTOTTA",
    "jelzo_kis_dontesi_kulonbseg":"KIS_DONTESI_KULONBSEG","jelzo_alacsony_utes_egyezes":"ALACSONY_UTES_EGYEZES",
    "jelzo_rs_elteres":"SAJAT_RS_ELTERES","jelzo_polaritas_elteres":"SAJAT_QRS_POLARITAS_ELTERES","jelzo_amplitudo_elteres":"SAJAT_AMPLITUDO_ELTERES"}

def magyarazati_jelzo_oszlopok(magyarazat: dict) -> dict:
    kodok = {kod.strip() for kod in str(magyarazat.get("magyarázati_kódok","")).split("|") if kod.strip()}
    return {oszlop:kod in kodok for oszlop,kod in MAGYARAZATI_JELZOK.items()}

def futasi_beallitasok() -> dict:
    return {"futasi_azonosito":FUTASI_AZONOSITO,"futas_utc":FUTAS_KEZDETE_UTC,"modell_verzio":MODELL_VERZIO,"aktiv_kiserleti_csoport":AKTIV_KISERLETI_CSOPORT,"referencia_jeloltkor":REFERENCIA_JELOLTKOR,"paciens_db":len(PACIENSLISTA),"pacienslista_json":json.dumps(PACIENSLISTA),"vezetes":VEZETES,"kezdo_mp":KEZDO_MP,"teszt_hosszok_mp_json":json.dumps(TESZT_HOSSZOK_MP),"max_teszt_rekord_paciensenkent":MAX_TESZT_REKORD_PACIENSENKENT,"jobb_arany":JOBB_ARANY,"alter_dimenzio":ALTER_DIMENZIO,"hankel_ablak_mp":hankel.HANKEL_ABLAK_MP,"szuro_also_hatar_hz":hankel.ALSO_HATAR_HZ,"szuro_felso_hatar_hz":hankel.FELSO_HATAR_HZ,"szuro_rend":hankel.SZURO_REND,"morfologiai_kiugro_szures":MORFOLOGIAI_KIUGRO_SZURES,"kiugro_mad_szorzo":hankel.KIUGRO_MAD_SZORZO,"min_kiugro_tobblet":hankel.MIN_KIUGRO_TOBBLET,"max_kiugro_arany":hankel.MAX_KIUGRO_ARANY,"min_megmentendo_kiugro_csoport":hankel.MIN_MEGMENTENDO_KIUGRO_CSOPORT,"kiugro_csoport_tavolsag_kuszob":hankel.KIUGRO_CSOPORT_TAVOLSAG_KUSZOB,"detektalasi_hiba_miatt_elutasitas":DETEKTALASI_HIBA_MIATT_ELUTASITAS,"min_detektalasi_lefedettseg":hankel.MIN_DETEKTALASI_LEFEDETTSEG,"max_szelso_rr_arany":hankel.MAX_SZELSO_RR_ARANY,"max_belso_rr_arany":hankel.MAX_BELSO_RR_ARANY,"min_talalati_arany":hankel.MIN_TALALATI_ARANY,"referencia_mappa":str(REFERENCIA_MAPPA),**MODELL_BEALLITASOK}

def csv_mentese(utvonal: Path,sorok: list[dict]) -> None:
    if not sorok:
        return
    oszlopok = list(dict.fromkeys(kulcs for sor in sorok for kulcs in sor))
    with utvonal.open("w",encoding="utf-8",newline="") as fajl:
        iro = csv.DictWriter(fajl,fieldnames=oszlopok,delimiter=";",extrasaction="ignore"); iro.writeheader(); iro.writerows(sorok)

EXCEL_FEJLEC_MAGYAR = {"valodi_paciens":"Valódi alany","teszt_rekord":"Tesztfelvétel","referencia_rekord":"Saját referenciafelvétel","vegso_becsles":"Modell tippje","vegso_helyes":"Helyes összerendelés","elfogadva":"Döntés elfogadva","biztonsagi_kategoria":"Döntés kategóriája","valodi_vegso_helyezes":"Valódi alany helyezése","azonositasi_eset":"Azonosítási eset","fel_nem_ismeres_okai":"A fel nem ismerés lehetséges okai","magyarázati_kódok":"Magyarázati kódok","minosegi_es_morfológiai_jelzesek":"Minőségi és morfológiai jelzések","detektalas_megbizhato":"R-csúcs-detekció megbízható","detektalasi_hibaokok":"Detektálási figyelmeztetések","median_rr_mp":"Medián RR (s)","rr_mad_mp":"RR MAD (s)","rr_robusztus_cv":"RR robusztus CV","becsult_pulzus_bpm":"Becsült pulzus (1/perc)","min_rr_mp":"Legrövidebb RR (s)","max_rr_mp":"Leghosszabb RR (s)","rr_relativ_elteres_referenciahoz":"RR relatív eltérése a saját referenciától","valodi_referencia_grassmann_tavolsag":"Saját referencia Grassmann-távolsága","nyertes_referencia_grassmann_tavolsag":"Nyertes referencia Grassmann-távolsága","valodi_morfologiai_hatrany":"Saját morfológiai hátrány","valodi_rs_elteres_z":"Saját R/S eltérés (robusztus z)","valodi_polaritas_elteres_z":"Saját polaritáseltérés (robusztus z)","valodi_amplitudo_elteres_z":"Saját amplitúdóeltérés (robusztus z)","elasztikus_becsles":"Elasztikus illesztés utáni tipp","valodi_elasztikus_helyezes":"Valódi alany elasztikus helyezése","valodi_elasztikus_alak_tavolsag":"Saját elasztikus alaktávolság","valodi_elasztikus_fazis_tavolsag":"Saját elasztikus fázistávolság","valodi_elasztikus_osszesitett_tavolsag":"Saját összesített elasztikus távolság","nyertes_elasztikus_osszesitett_tavolsag":"Nyertes összesített elasztikus távolság","dontesi_kulonbseg":"Első–második döntési különbség","grassmann_kuszobon_beluli_utesek_aranya":"Küszöbön belüli ütések aránya","r_csucsok":"R-csúcsok száma","azonositashoz_megtartott_utesek":"Azonosításhoz megtartott ütések","hibas_utesek":"Technikailag hibás ütések","morfologiai_kiugrok":"Eltávolított morfológiai kiugrók","hiba":"Feldolgozási hiba"}

MEZOMAGYARAZATOK = {
    "biztonsagi_kategoria":"A helyesség és az elfogadási szabály együttes, négyállapotú eredménye. A tévesen elfogadott döntés a legsúlyosabb.",
    "fel_nem_ismeres_okai":"A mért eltérésekből származó, ellenőrizhető lehetséges hozzájáruló tényezők. Nem orvosi diagnózis és nem bizonyított ok-okozat.",
    "fo_diagnozis_magyar":"A PTB fejléc fődiagnózisának magyar megfeleltetése; az eredeti angol szöveg külön oszlopban megmarad.",
    "median_rr_mp":"Az egymást követő R-csúcsok közötti idők mediánja másodpercben.",
    "rr_mad_mp":"Az RR-idők mediántól vett abszolút eltéréseinek mediánja; kiugrókkal szemben robusztus szóródásmutató.",
    "rr_robusztus_cv":"1,4826 × RR-MAD / medián RR. A ritmus relatív változékonyságát írja le.",
    "valodi_referencia_grassmann_tavolsag":"A tesztütések és a valódi alany referenciaaltere közötti medián alak-/altértávolság; kisebb érték jelent nagyobb hasonlóságot.",
    "valodi_morfologiai_hatrany":"A saját és a nyertes referencia Grassmann-távolságának különbsége. Pozitív értéknél a nyertes morfológiailag közelebb volt.",
    "valodi_rs_elteres_z":"Az R/S jellemző saját referenciától mért eltérése a referencia robusztus skálájához viszonyítva.",
    "valodi_polaritas_elteres_z":"A QRS-polaritási index saját referenciától mért, robusztusan skálázott eltérése.",
    "valodi_amplitudo_elteres_z":"A QRS-amplitúdó saját referenciától mért, robusztusan skálázott eltérése.",
    "valodi_elasztikus_alak_tavolsag":"Az SRVF-alapú illesztés után megmaradó amplitúdó-/alakeltérés normalizált mediánja; kisebb a jobb.",
    "valodi_elasztikus_fazis_tavolsag":"A saját referenciához szükséges időtorzítás normalizált mediánja; a QRS-szélesség és más időzítési eltérés ezért nem tűnik el büntetés nélkül.",
    "valodi_elasztikus_osszesitett_tavolsag":"A normalizált elasztikus alak- és fázistávolság beállított arányú összege.",
    "dontesi_kulonbseg":"A második és első végső pontszám különbsége. Kisebb érték bizonytalanabb rangsort jelent.",
    "grassmann_kuszobon_beluli_utesek_aranya":"A nyertes referenciához az abszolút Grassmann-küszöbön belül került tesztütések aránya.",
    "jelzo_detektalasi_minoseg":"Igaz, ha az R-csúcsok lefedettsége, szélső vagy belső RR-távolsága, illetve találati aránya gyanús.",
    "jelzo_rr_valtozekonysag":"Igaz, ha az RR robusztus CV meghaladja a beállított határt.",
    "jelzo_sajat_morfologiai_elteres":"Igaz, ha a tesztalak a saját referenciaalaktól nagy távolságra került.",
    "jelzo_idegen_morfologiailag_kozelebb":"Igaz, ha egy idegen referencia érdemben közelebb volt a saját referenciánál.",
    "jelzo_rs_elteres":"Igaz, ha az R/S arány a saját referenciától több mint a beállított robusztus z-határral tért el.",
    "jelzo_polaritas_elteres":"Igaz, ha a QRS-polaritás a saját referenciától több mint a beállított robusztus z-határral tért el.",
    "jelzo_amplitudo_elteres":"Igaz, ha az amplitúdó a saját referenciától több mint a beállított robusztus z-határral tért el. Elektróda- és erősítésváltozás is okozhatja.",
    "PR/P-időzítés":"A jelenlegi modell nem méri, ezért az Excelben sincs ilyen döntési változó. Később csak validált P-hullám-detektálással adható hozzá."
}

def excel_ertek(ertek):
    if isinstance(ertek,np.generic):
        ertek = ertek.item()
    if isinstance(ertek,(dict,list,tuple,set)):
        return json.dumps(ertek,ensure_ascii=False,default=str)
    if isinstance(ertek,Path):
        return str(ertek)
    if isinstance(ertek,float) and not np.isfinite(ertek):
        return None
    return ertek

def mezo_automatikus_magyarazata(kulcs: str) -> str:
    if kulcs in MEZOMAGYARAZATOK:
        return MEZOMAGYARAZATOK[kulcs]
    if kulcs.startswith("teszt_"):
        return "A tesztfelvételen mért jellemző eloszlásának összefoglaló statisztikája; a név vége jelzi a mediánt, MAD-et, robusztus szórást, mérhetőségi arányt vagy minőséget."
    if kulcs.startswith(("valodi_referencia_","valodi_rs_","valodi_qrs_","valodi_amplitudo_")):
        return "A tesztfelvétel és a valódi alany saját referenciája közötti összehasonlításból származó mutató."
    if kulcs.startswith(("nyertes_referencia_","nyertes_rs_","nyertes_qrs_","nyertes_amplitudo_")):
        return "A tesztfelvétel és a modell által nyertesnek választott referencia közötti összehasonlításból származó mutató."
    if kulcs.startswith("detektalas_"):
        return "Az R-csúcs-detekció minőségellenőrzésének auditértéke; a küszöbök a Modellbeállítások lapon találhatók."
    if kulcs.startswith("kiugroszures_"):
        return "A morfológiai kiugrószűrés auditértéke. A szűrés a koherens kisebbségi ütéscsoportokat megtartja."
    if kulcs.startswith("jelzo_"):
        return "Logikai figyelmeztető jelző: IGAZ esetén az adott eltérés szerepet kaphatott az eredmény értelmezésében."
    if kulcs.endswith("_json"):
        return "Géppel újra feldolgozható, részletes auditadat JSON formátumban."
    if kulcs.endswith(("_median","_mad","_robusztus_szoras","_ervenyes_arany","_ervenyes_db","_hianyzo_db","_minosegi_median")):
        return "Referencia- vagy tesztjellemző eloszlási/minőségi összefoglalója; a mezőnév vége jelzi a statisztika típusát."
    return "A futás nyers auditmezője. Pontos számítási módja az azonos nevű kódváltozónál ellenőrizhető."

def munkalap_tabla(ws,sorok: list[dict],oszlopok: list[str] | None = None,magyar_fejlec: bool = False,tabla_nev: str = "Adattabla") -> None:
    if oszlopok is None:
        oszlopok = list(dict.fromkeys(kulcs for sor in sorok for kulcs in sor))
    if not oszlopok:
        oszlopok = ["megjegyzes"]; sorok = [{"megjegyzes":"Ehhez a munkalaphoz ebben a futásban nem keletkezett adat."}]
    fejlec = [EXCEL_FEJLEC_MAGYAR.get(kulcs,kulcs) if magyar_fejlec else kulcs for kulcs in oszlopok]
    ws.append(fejlec)
    for sor in sorok:
        ws.append([excel_ertek(sor.get(kulcs)) for kulcs in oszlopok])
    for cella in ws[1]:
        cella.fill = PatternFill("solid",fgColor="1F4E78"); cella.font = Font(color="FFFFFF",bold=True); cella.alignment = Alignment(horizontal="center",vertical="center",wrap_text=True)
    ws.freeze_panes = "A2"; ws.sheet_view.showGridLines = False; ws.auto_filter.ref = ws.dimensions
    if sorok and oszlopok:
        tabla = Table(displayName=re.sub(r"[^A-Za-z0-9_]","_",tabla_nev),ref=f"A1:{get_column_letter(len(oszlopok))}{len(sorok) + 1}")
        tabla.tableStyleInfo = TableStyleInfo(name="TableStyleMedium2",showFirstColumn=False,showLastColumn=False,showRowStripes=True,showColumnStripes=False); ws.add_table(tabla)
    hosszu_oszlopok = {"fel_nem_ismeres_okai","minosegi_es_morfológiai_jelzesek","detektalasi_hibaokok","hiba","magyarázati_kódok"}
    for i,kulcs in enumerate(oszlopok,start=1):
        ertek_hosszak = [len(str(EXCEL_FEJLEC_MAGYAR.get(kulcs,kulcs)))] + [len(str(excel_ertek(sor.get(kulcs)) or "")) for sor in sorok[:250]]
        ws.column_dimensions[get_column_letter(i)].width = 55 if kulcs in hosszu_oszlopok else min(max(max(ertek_hosszak,default=10) + 2,11),28)
        if kulcs in hosszu_oszlopok:
            for cella in ws[get_column_letter(i)][1:]:
                cella.alignment = Alignment(vertical="top",wrap_text=True)
    fejlec_index = {kulcs:i + 1 for i,kulcs in enumerate(oszlopok)}
    for kulcs in ("vegso_helyes","elfogadva"):
        if kulcs in fejlec_index and len(sorok) > 0:
            betu = get_column_letter(fejlec_index[kulcs]); tartomany = f"{betu}2:{betu}{len(sorok) + 1}"
            ws.conditional_formatting.add(tartomany,CellIsRule(operator="equal",formula=["TRUE"],fill=PatternFill("solid",fgColor="C6EFCE")))
            ws.conditional_formatting.add(tartomany,CellIsRule(operator="equal",formula=["FALSE"],fill=PatternFill("solid",fgColor="FFC7CE")))
    if sorok:
        for kulcs in [k for k in fejlec_index if k.startswith("jelzo_")]:
            betu = get_column_letter(fejlec_index[kulcs]); ws.conditional_formatting.add(f"{betu}2:{betu}{len(sorok) + 1}",CellIsRule(operator="equal",formula=["TRUE"],fill=PatternFill("solid",fgColor="FCE4D6")))

def excel_mentese(eredmenyek: list[dict],rangsorok: list[dict],hibak: list[dict],csoportos: list[dict]) -> Path:
    wb = Workbook(); wb.remove(wb.active)
    sikertelen = [s for s in eredmenyek if not s.get("vegso_helyes")]
    bizonytalan = [s for s in eredmenyek if not s.get("elfogadva")]
    kiemelt = ["valodi_paciens","teszt_rekord","referencia_rekord","vegso_becsles","vegso_helyes","elfogadva","biztonsagi_kategoria","valodi_vegso_helyezes","minosegi_es_morfológiai_jelzesek","detektalas_megbizhato","detektalasi_hibaokok","r_csucsok","azonositashoz_megtartott_utesek","hibas_utesek","morfologiai_kiugrok","median_rr_mp","rr_mad_mp","rr_robusztus_cv","becsult_pulzus_bpm","min_rr_mp","max_rr_mp","rr_relativ_elteres_referenciahoz","valodi_referencia_grassmann_tavolsag","nyertes_referencia_grassmann_tavolsag","valodi_morfologiai_hatrany","valodi_rs_elteres_z","valodi_polaritas_elteres_z","valodi_amplitudo_elteres_z","valodi_elasztikus_alak_tavolsag","valodi_elasztikus_fazis_tavolsag","valodi_elasztikus_osszesitett_tavolsag","nyertes_elasztikus_osszesitett_tavolsag","dontesi_kulonbseg","grassmann_kuszobon_beluli_utesek_aranya",*MAGYARAZATI_JELZOK]
    kiemelt[3:3] = ["grassmann_becsles","top4_kozos_suly_becsles","elasztikus_becsles","globalis_kombinalt_becsles","valodi_grassmann_helyezes","valodi_top4_helyezes","valodi_elasztikus_helyezes","valodi_globalis_kombinalt_helyezes"]
    munkalap_tabla(wb.create_sheet("Sikertelen esetek"),sikertelen,[k for k in kiemelt if any(k in s for s in eredmenyek)],True,"SikertelenEsetek")
    munkalap_tabla(wb.create_sheet("Bizonytalan esetek"),bizonytalan,[k for k in kiemelt if any(k in s for s in eredmenyek)],True,"BizonytalanEsetek")
    munkalap_tabla(wb.create_sheet("Azonosítások"),eredmenyek,tabla_nev="Azonositasok")
    audit_oszlopok = [k for k in list(dict.fromkeys(kulcs for sor in eredmenyek for kulcs in sor)) if k in ("valodi_paciens","teszt_rekord","referencia_rekord") or k.startswith(("detektalas_","kiugroszures_","teszt_","elasztikus_")) or k.endswith("_json") or k in ("r_csucsok","elkülönített_utesek","technikailag_elfogadott_utesek","morfologiai_kiugrok","azonositashoz_megtartott_utesek","hibas_utesek")]
    munkalap_tabla(wb.create_sheet("Jelminőségi audit"),eredmenyek,audit_oszlopok,tabla_nev="JelminosegiAudit")
    munkalap_tabla(wb.create_sheet("Teljes rangsor"),rangsorok,tabla_nev="TeljesRangsor")
    munkalap_tabla(wb.create_sheet("Feldolgozási hibák"),hibak,magyar_fejlec=True,tabla_nev="FeldolgozasiHibak")
    beallitasok = [{"beallitas":kulcs,"ertek":excel_ertek(ertek)} for kulcs,ertek in futasi_beallitasok().items()]; munkalap_tabla(wb.create_sheet("Modellbeállítások"),beallitasok,magyar_fejlec=True,tabla_nev="Modellbeallitasok")
    osszes_mezo = list(dict.fromkeys(kulcs for sorok in (eredmenyek,rangsorok,hibak,csoportos) for sor in sorok for kulcs in sor)); osszes_mezo.extend(k for k in MEZOMAGYARAZATOK if k not in osszes_mezo)
    mezok = [{"mező":kulcs,"magyar_név":EXCEL_FEJLEC_MAGYAR.get(kulcs,kulcs),"értelmezés":mezo_automatikus_magyarazata(kulcs)} for kulcs in osszes_mezo]; munkalap_tabla(wb.create_sheet("Mezőmagyarázat"),mezok,tabla_nev="Mezomagyarazat")
    for ws in wb.worksheets:
        ws.auto_filter.ref = ws.dimensions if ws.max_row > 1 else None
        ws.sheet_properties.pageSetUpPr.fitToPage = True; ws.page_setup.fitToWidth = 1; ws.page_setup.fitToHeight = 0; ws.sheet_properties.outlinePr.summaryBelow = True
    wb.save(EXCEL_FAJL); return EXCEL_FAJL

def eredmenyek_csv_mentese(eredmenyek: list[dict],rangsorok: list[dict],hibak: list[dict]) -> tuple[Path,Path,Path,Path,Path]:
    csv_mentese(EREDMENY_CSV,eredmenyek); csv_mentese(RANGSOR_CSV,rangsorok); csv_mentese(HIBAK_CSV,hibak)
    excel_fajl = excel_mentese(eredmenyek,rangsorok,hibak)
    return EREDMENY_CSV,RANGSOR_CSV,HIBAK_CSV,excel_fajl

def main() -> None:
    if ELASZTIKUS_ILLESZTES and elastic_distance is None:
        raise ImportError("Az elasztikus illesztéshez telepítsd az fdasrsf csomagot: pip install fdasrsf")
    print("Modell: Grassmann top–4 + közös súlyú R/S és polaritás + R-horgonypontos elasztikus illesztés + magyarázat")
    print(f"Súlymaximumok: R/S={RS_MAX_KOZOS_SULY:.4f}, polaritás={POLARITAS_MAX_KOZOS_SULY:.4f}, elasztikus={ELASZTIKUS_MAX_KOZOS_SULY:.4f}, amplitúdó={AMPLITUDO_MAX_KOZOS_SULY:.4f}")
    print(f"Kísérleti csoport: {AKTIV_KISERLETI_CSOPORT}; referencia-jelöltkör: {REFERENCIA_JELOLTKOR}; referenciamappa: {REFERENCIA_MAPPA}")
    betoltott_referenciak = referenciak_betoltese()
    if REFERENCIA_JELOLTKOR == "aktiv":
        referenciak = {paciens_id:referencia for paciens_id,referencia in betoltott_referenciak.items() if paciens_id in PACIENSLISTA}
    elif REFERENCIA_JELOLTKOR == "osszes":
        referenciak = betoltott_referenciak
    else:
        raise ValueError("A REFERENCIA_JELOLTKOR csak 'aktiv' vagy 'osszes' lehet.")
    if len(referenciak) < 2:
        raise ValueError(f"Az azonosításhoz legalább két referencia kell, de csak {len(referenciak)} érhető el.")
    print(f"Azonosítási jelöltek száma: {len(referenciak)}")
    eredmenyek: list[dict] = []; rangsorok: list[dict] = []; hibak: list[dict] = []
    osszes = grassmann_helyes_db = egyezesi_helyes_db = top4_helyes_db = elasztikus_helyes_db = globalis_kombinalt_helyes_db = vegso_helyes_db = helyes_elfogadott_db = elasztikus_hasznalat_db = amplitudo_hasznalat_db = 0
    top4_javult = top4_romlott = elasztikus_javult = elasztikus_romlott = amplitudo_javult = amplitudo_romlott = 0
    for valodi_paciens_id in PACIENSLISTA:
        try:
            if valodi_paciens_id not in referenciak:
                print(f"[KIHAGYVA] patient{valodi_paciens_id:03d}: nincs kombinált referencia."); continue
            rekordlista = ptb_rekordok(valodi_paciens_id); referencia_rekord = referenciak[valodi_paciens_id]["rekord_nev"]
            teszt_rekordok = [r for r in rekordlista if r != referencia_rekord]
            if MAX_TESZT_REKORD_PACIENSENKENT is not None:
                teszt_rekordok = teszt_rekordok[:MAX_TESZT_REKORD_PACIENSENKENT]
            print(f"\n[PÁCIENS] patient{valodi_paciens_id:03d}, referencia={referencia_rekord}, tesztek={teszt_rekordok}")
            for teszt_rekord in teszt_rekordok:
                for teszt_hossz_mp in TESZT_HOSSZOK_MP:
                    try:
                        feldolgozott = uj_felvetel_altereinek_keszitese(valodi_paciens_id,teszt_rekord,KEZDO_MP,teszt_hossz_mp)
                        azonositas = felvetel_azonositasa(feldolgozott["elfogadott_alterek"],referenciak)
                        grassmann_helyes = azonositas["grassmann_becsles"] == valodi_paciens_id; egyezesi_helyes = azonositas["egyezesi_becsles"] == valodi_paciens_id; top4_helyes = azonositas["top4_becsles"] == valodi_paciens_id; elasztikus_helyes = azonositas["elasztikus_becsles"] == valodi_paciens_id; globalis_kombinalt_helyes = azonositas["globalis_kombinalt_becsles"] == valodi_paciens_id; vegso_helyes = azonositas["becsult_paciens_id"] == valodi_paciens_id
                        osszes += 1; grassmann_helyes_db += int(grassmann_helyes); egyezesi_helyes_db += int(egyezesi_helyes); top4_helyes_db += int(top4_helyes); elasztikus_helyes_db += int(elasztikus_helyes); globalis_kombinalt_helyes_db += int(globalis_kombinalt_helyes); vegso_helyes_db += int(vegso_helyes)
                        helyes_elfogadott_db += int(vegso_helyes and azonositas["elfogadva"]); elasztikus_hasznalat_db += int(azonositas["elasztikus"]["hasznalva"]); amplitudo_hasznalat_db += int(azonositas["amplitudo"]["hasznalva"])
                        top4_javult += int(not grassmann_helyes and top4_helyes); top4_romlott += int(grassmann_helyes and not top4_helyes); elasztikus_javult += int(not top4_helyes and elasztikus_helyes); elasztikus_romlott += int(top4_helyes and not elasztikus_helyes); amplitudo_javult += int(not elasztikus_helyes and vegso_helyes); amplitudo_romlott += int(elasztikus_helyes and not vegso_helyes)
                        legjobb,masodik = azonositas["legjobb"],azonositas["masodik"]; valodi_vegso_hely,valodi_adat = helyezes_es_adat(azonositas["rangsor"],valodi_paciens_id)
                        if valodi_adat is None:
                            raise RuntimeError("A valódi páciens nincs benne az azonosítási jelöltkörben.")
                        rs_meta = azonositas["top4"]["rs"]; pol_meta = azonositas["top4"]["polaritas"]; elasztikus_meta = azonositas["elasztikus"]; amp_meta = azonositas["amplitudo"]; magyarazat = felismeresi_magyarazat(valodi_paciens_id,feldolgozott,azonositas,referenciak); rr = feldolgozott["rr_statisztikak"]
                        tippelt_id = int(azonositas["becsult_paciens_id"]); tippelt_referencia_rekord = referenciak[tippelt_id]["rekord_nev"]
                        kozos = {"futasi_azonosito":FUTASI_AZONOSITO,"modell":MODELL_VERZIO,"aktiv_kiserleti_csoport":AKTIV_KISERLETI_CSOPORT,"referencia_jeloltkor":REFERENCIA_JELOLTKOR,"beallitasok_json":json.dumps(futasi_beallitasok(),ensure_ascii=False,default=str),"valodi_paciens":f"patient{valodi_paciens_id:03d}","teszt_rekord":teszt_rekord,"teszt_hossz_mp":teszt_hossz_mp,}
                        eredmenyek.append({**kozos,**magyarazat,**rr,"grassmann_becsles":f"patient{azonositas['grassmann_becsles']:03d}","egyezesi_becsles":f"patient{azonositas['egyezesi_becsles']:03d}","top4_kozos_suly_becsles":f"patient{azonositas['top4_becsles']:03d}","elasztikus_becsles":f"patient{azonositas['elasztikus_becsles']:03d}","globalis_kombinalt_becsles":f"patient{azonositas['globalis_kombinalt_becsles']:03d}","vegso_becsles":f"patient{azonositas['becsult_paciens_id']:03d}","grassmann_helyes":grassmann_helyes,"egyezesi_helyes":egyezesi_helyes,"top4_kozos_suly_helyes":top4_helyes,"elasztikus_helyes":elasztikus_helyes,"globalis_kombinalt_helyes":globalis_kombinalt_helyes,"vegso_helyes":vegso_helyes,"grassmannrol_top4_valtozas":valtozas_cimke(grassmann_helyes,top4_helyes),"elasztikussal_valtozas":valtozas_cimke(top4_helyes,elasztikus_helyes),"amplitudoval_valtozas":valtozas_cimke(elasztikus_helyes,vegso_helyes),"elfogadva":azonositas["elfogadva"],"r_csucsok":feldolgozott["r_csucsok_szama"],"elkülönített_utesek":feldolgozott["szivveresek_szama"],"technikailag_elfogadott_utesek":feldolgozott["technikailag_elfogadott_utesek"],"morfologiai_kiugrok":len(feldolgozott["morfologiai_kiugrok"]),"azonositashoz_megtartott_utesek":len(feldolgozott["elfogadott_alterek"]),"hibas_utesek":len(feldolgozott["hibas_utesek"]),"elasztikus_gorbek_szama":feldolgozott["elasztikus_gorbek_szama"],"elasztikus_hibas_gorbek_szama":feldolgozott["elasztikus_hibas_gorbek_szama"],"detektalas_megbizhato":feldolgozott["detektalasi_minoseg"]["megbizhato"],"detektalasi_hibaokok":" | ".join(feldolgozott["detektalasi_minoseg"]["hibaokok"]),"grassmann_top1":f"patient{azonositas['grassmann_becsles']:03d}","grassmann_top2":f"patient{next(a['paciens_id'] for a in azonositas['rangsor'] if a['grassmann_helyezes'] == 2):03d}","rs_hasznalva":rs_meta["hasznalva"],"rs_hasznalati_ok":rs_meta["ok"],"rs_kozos_suly":rs_meta["kozos_suly"],"rs_kozos_megbizhatosag":rs_meta["kozos_megbizhatosag"],"rs_kozos_skala":rs_meta["kozos_skala"],"rs_tavolsag_kulonbseg":rs_meta["tavolsag_kulonbseg"],"rs_kedvezmenyezett":f"patient{rs_meta['kedvezmenyezett_paciens']:03d}" if rs_meta["kedvezmenyezett_paciens"] is not None else "","polaritas_hasznalva":pol_meta["hasznalva"],"polaritas_hasznalati_ok":pol_meta["ok"],"polaritas_kozos_suly":pol_meta["kozos_suly"],"polaritas_kozos_megbizhatosag":pol_meta["kozos_megbizhatosag"],"polaritas_kozos_skala":pol_meta["kozos_skala"],"polaritas_tavolsag_kulonbseg":pol_meta["tavolsag_kulonbseg"],"polaritas_kedvezmenyezett":f"patient{pol_meta['kedvezmenyezett_paciens']:03d}" if pol_meta["kedvezmenyezett_paciens"] is not None else "","rs_es_polaritas_egyezik":azonositas["top4"]["mindketto_azonosat_tamogat"],"elasztikus_hasznalva":elasztikus_meta["hasznalva"],"elasztikus_hasznalati_ok":elasztikus_meta["ok"],"elasztikus_kozos_suly":elasztikus_meta["kozos_suly"],"elasztikus_kozos_megbizhatosag":elasztikus_meta["kozos_megbizhatosag"],"elasztikus_tavolsag_kulonbseg":elasztikus_meta["tavolsag_kulonbseg"],"elasztikus_kedvezmenyezett":f"patient{elasztikus_meta['kedvezmenyezett_paciens']:03d}" if elasztikus_meta["kedvezmenyezett_paciens"] is not None else "","elasztikus_hibak_json":json.dumps(elasztikus_meta["hibak"],ensure_ascii=False),"amplitudo_ujrarangsor_hasznalva":amp_meta["hasznalva"],"amplitudo_ujrarangsor_ok":amp_meta["ok"],"amplitudo_kozos_suly":amp_meta["kozos_suly"],"teszt_amplitudo_ervenyes_arany":amp_meta["ervenyes_arany"],"teszt_amplitudo_log_robusztus_szoras":amp_meta["log_robusztus_szoras"],"legjobb_vegso_pontszam":legjobb["vegso_pontszam"],"legjobb_grassmann_tavolsag":legjobb["median_grassmann_tavolsag"],"masodik_paciens":f"patient{masodik['paciens_id']:03d}" if masodik else "","masodik_vegso_pontszam":masodik["vegso_pontszam"] if masodik else float("nan"),"dontesi_kulonbseg":azonositas["dontesi_kulonbseg"],"grassmann_kuszobon_beluli_utesek_aranya":legjobb["grassmann_kuszobon_beluli_arany"],"valodi_grassmann_helyezes":valodi_adat["grassmann_helyezes"] if valodi_adat else None,"valodi_top4_helyezes":valodi_adat["top4_helyezes"] if valodi_adat else None,"valodi_elasztikus_helyezes":valodi_adat["elasztikus_helyezes"] if valodi_adat else None,"valodi_globalis_kombinalt_helyezes":valodi_adat["globalis_kombinalt_helyezes"] if valodi_adat else None,"valodi_vegso_helyezes":valodi_vegso_hely})
                        for jelolt in azonositas["rangsor"]:
                            rangsorok.append({**kozos,"vegso_helyezes":jelolt["vegso_helyezes"],"elasztikus_helyezes":jelolt["elasztikus_helyezes"],"top4_helyezes":jelolt["top4_helyezes"],"globalis_kombinalt_helyezes":jelolt["globalis_kombinalt_helyezes"],"grassmann_helyezes":jelolt["grassmann_helyezes"],"top4_jelolt":jelolt["top4_jelolt"],"jelolt_paciens":f"patient{jelolt['paciens_id']:03d}","vegso_pontszam":jelolt["vegso_pontszam"],"elasztikus_pontszam":jelolt["elasztikus_pontszam"],"kombinalt_pontszam":jelolt["kombinalt_pontszam"],"grassmann_tavolsag":jelolt["median_grassmann_tavolsag"],"rs_nyers_kulonbseg":jelolt["median_rs_kulonbseg"],"rs_referencia_szoras":jelolt["median_rs_referencia_szoras"],"rs_megbizhatosag":jelolt["median_rs_megbizhatosag"],"rs_kozos_tavolsag":jelolt["rs_kozos_tavolsag"],"polaritas_nyers_kulonbseg":jelolt["median_qrs_polaritas_kulonbseg"],"polaritas_referencia_szoras":jelolt["median_qrs_polaritas_referencia_szoras"],"polaritas_megbizhatosag":jelolt["median_qrs_polaritas_megbizhatosag"],"polaritas_kozos_tavolsag":jelolt["polaritas_kozos_tavolsag"],"elasztikus_alak_tavolsag":jelolt["median_elasztikus_alak_tavolsag"],"elasztikus_fazis_tavolsag":jelolt["median_elasztikus_fazis_tavolsag"],"elasztikus_osszesitett_tavolsag":jelolt["median_elasztikus_osszesitett_tavolsag"],"elasztikus_hasznalt_arany":jelolt["elasztikus_hasznalt_arany"],"elasztikus_teszt_utesek":jelolt["elasztikus_teszt_utesek"],"elasztikus_ervenyes_utesek":jelolt["elasztikus_ervenyes_utesek"],"elasztikus_referencia_sablonok":jelolt["elasztikus_referencia_sablonok"],"elasztikus_hiba":jelolt["elasztikus_hiba"],"amplitudo_nyers_kulonbseg":jelolt["median_amplitudo_kulonbseg"],"amplitudo_referencia_szoras":jelolt["median_amplitudo_referencia_szoras"],"amplitudo_megbizhatosag":jelolt["median_amplitudo_megbizhatosag"],"amplitudo_kozos_tavolsag":jelolt["amplitudo_kozos_tavolsag"],"rs_hasznalt_arany":jelolt["rs_hasznalt_arany"],"polaritasi_hasznalt_arany":jelolt["qrs_polaritas_hasznalt_arany"],"amplitudo_hasznalt_arany":jelolt["amplitudo_hasznalt_arany"],"rs_kozos_suly":rs_meta["kozos_suly"],"polaritas_kozos_suly":pol_meta["kozos_suly"],"elasztikus_kozos_suly":elasztikus_meta["kozos_suly"] if jelolt["top4_jelolt"] else 0.0,"amplitudo_kozos_suly":amp_meta["kozos_suly"] if jelolt["top4_jelolt"] else 0.0,"atlag_grassmann_tavolsag":jelolt["atlag_grassmann_tavolsag"],"minimum_grassmann_tavolsag":jelolt["minimum_grassmann_tavolsag"],"maximum_grassmann_tavolsag":jelolt["maximum_grassmann_tavolsag"],"p90_grassmann_tavolsag":jelolt["p90_grassmann_tavolsag"],"grassmann_kuszobon_beluli_utesek_aranya":jelolt["grassmann_kuszobon_beluli_arany"]})
                            rangsorok[-1].update({"dominans_referencia_csoport":jelolt["dominans_referencia_csoport"],"dominans_referencia_csoport_arany":jelolt["dominans_referencia_csoport_arany"],"dominans_referencia_csoport_elemszam":jelolt["dominans_referencia_csoport_elemszam"]})
                            for kulcs in KOMBINALT_JELLEMZOK:
                                for statisztika in ("median","mad","robusztus_szoras","ervenyes_arany","ervenyes_db","hianyzo_db","minosegi_median"):
                                    rangsorok[-1][f"referencia_{kulcs}_{statisztika}"] = jelolt[f"dominans_referencia_{kulcs}_{statisztika}"]
                        allapot = "HELYES" if vegso_helyes else "HIBÁS"
                        print(f"  [{allapot}] {teszt_rekord}: Grassmann=patient{azonositas['grassmann_becsles']:03d}, top4=patient{azonositas['top4_becsles']:03d}, elasztikus=patient{azonositas['elasztikus_becsles']:03d}, végső=patient{azonositas['becsult_paciens_id']:03d}, eset={magyarazat['azonositasi_eset']}, elfogadva={azonositas['elfogadva']}")
                        print(f"    [ELASZTIKUS] használva={elasztikus_meta['hasznalva']}, közös súly={elasztikus_meta['kozos_suly']:.4f}, távolságterjedelem={elasztikus_meta['tavolsag_kulonbseg']:.4f}, érvényes top jelöltek={elasztikus_meta['ervenyes_top_jeloltek']}; {elasztikus_meta['ok']}")
                        if not vegso_helyes:
                            print(f"    [MAGYARÁZAT] {magyarazat['fel_nem_ismeres_okai']}")
                    except Exception as hiba:
                        hibak.append({"futasi_azonosito":FUTASI_AZONOSITO,"modell":MODELL_VERZIO,"aktiv_kiserleti_csoport":AKTIV_KISERLETI_CSOPORT,"referencia_jeloltkor":REFERENCIA_JELOLTKOR,"beallitasok_json":json.dumps(futasi_beallitasok(),ensure_ascii=False,default=str),"valodi_paciens":f"patient{valodi_paciens_id:03d}","teszt_rekord":teszt_rekord,"referencia_rekord":referencia_rekord,"teszt_hossz_mp":teszt_hossz_mp,"hiba":str(hiba),})
                        print(f"  [HIBA] {teszt_rekord}, {teszt_hossz_mp:g} s: {hiba}")
        except Exception as hiba:
            print(f"[HIBA] patient{valodi_paciens_id:03d}: {hiba}")
    eredmeny_fajl,rangsor_fajl,hiba_fajl,excel_fajl = eredmenyek_csv_mentese(eredmenyek,rangsorok,hibak)
    if not eredmenyek:
        print("\nNem keletkezett kiértékelhető eredmény."); print(f"Feldolgozási hibák: {hiba_fajl}"); print(f"Excel-összefoglaló: {excel_fajl}"); return
    print("\n" + "=" * 70)
    print(f"Megkísérelt tesztfelvételek: {osszes + len(hibak)}, sikeresen kiértékelve: {osszes}, feldolgozási hiba: {len(hibak)}")
    print(f"Csak Grassmann: {grassmann_helyes_db}/{osszes} = {100 * grassmann_helyes_db / osszes:.2f}%")
    print(f"Top–4 egyezési szabály: {egyezesi_helyes_db}/{osszes} = {100 * egyezesi_helyes_db / osszes:.2f}%")
    print(f"Top–4 közös súlyú R/S + polaritás: {top4_helyes_db}/{osszes} = {100 * top4_helyes_db / osszes:.2f}%")
    print(f"Top–4 + R-horgonypontos elasztikus illesztés: {elasztikus_helyes_db}/{osszes} = {100 * elasztikus_helyes_db / osszes:.2f}%")
    print(f"Diagnosztikai globális kombinált rangsor: {globalis_kombinalt_helyes_db}/{osszes} = {100 * globalis_kombinalt_helyes_db / osszes:.2f}%")
    print(f"Végső modell: {vegso_helyes_db}/{osszes} = {100 * vegso_helyes_db / osszes:.2f}%")
    print(f"Top–4 közös súly: javított={top4_javult}, rontott={top4_romlott}")
    print(f"Elasztikus illesztés: használva={elasztikus_hasznalat_db}, javított={elasztikus_javult}, rontott={elasztikus_romlott}")
    print(f"Amplitúdó: használva={amplitudo_hasznalat_db}, javított={amplitudo_javult}, rontott={amplitudo_romlott}")
    print(f"Helyes és elfogadott: {helyes_elfogadott_db}/{osszes} = {100 * helyes_elfogadott_db / osszes:.2f}%")
    print(f"Összesítő eredményfájl: {eredmeny_fajl}")
    print(f"Teljes rangsor: {rangsor_fajl}")
    print(f"Feldolgozási hibák: {hiba_fajl}")
    print(f"Excel-összefoglaló: {excel_fajl}")

if __name__ == "__main__":
    main()
