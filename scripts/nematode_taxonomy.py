#!/usr/bin/env python3
"""
nematode_taxonomy.py
--------------------
Clasificación taxonómica de Nematoda en los 6 clados (Blaxter et al. 1998 + Clado C basal marino)
basada en los linajes oficiales de NCBI Taxonomy:

- Clado I:   Enoplea -> Dorylaimia (Trichinellida/Trichocephalida, Mermithida, Dorylaimida, Mononchida, Dioctophymatida)
- Clado II:  Enoplea -> Enoplia (Enoplida, Triplonchida, Ironida, Alaimida)
- Clado III: Chromadorea -> Rhabditida -> Spirurina (Ascaridomorpha, Spiruromorpha, Oxyuridomorpha, Rhigonematomorpha)
- Clado IV:  Chromadorea -> Rhabditida -> Tylenchina (Tylenchomorpha, Cephalobomorpha, Panagrolaimomorpha, Strongyloides, Steinernema)
- Clado V:   Chromadorea -> Rhabditida -> Rhabditina (Rhabditomorpha, Diplogasteromorpha, Strongylida, Heterorhabditis)
- Clado C:   Chromadorea basal marino (Chromadorida, Desmodorida, Desmoscolecida, Monhysterida, Araeolaimida, Plectida)
"""

import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

# Archivo de caché de taxonomía por defecto
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_TAXONOMY_CACHE = os.path.join(SCRIPT_DIR, "taxonomy_cache.json")

CLADE_NAMES = {
    "clado_1": "Clado I (Dorylaimia: Trichinellida, Mermithida, Dorylaimida, Mononchida)",
    "clado_2": "Clado II (Enoplia: Triplonchida, Enoplida, Ironida, Alaimida)",
    "clado_3": "Clado III (Spirurina: Ascaridida, Spirurida, Oxyurida, Rhigonematida)",
    "clado_4": "Clado IV (Tylenchina: Tylenchida, Aphelenchida, Strongyloides, Steinernema, Cephalobidae)",
    "clado_5": "Clado V (Rhabditina: Rhabditomorpha, Diplogasteromorpha, Strongylida, Heterorhabditis)",
    "clado_C": "Clado C (Chromadoria basal marino: Chromadorida, Desmodorida, Monhysterida, Araeolaimida, Plectida, Desmoscolecida)",
    "clado_desconocido": "Clado No Determinado / No Clasificado"
}

# Diccionario de respaldo offline extenso
CLADE_GENERA = {
    "clado_1": {
        # Trichinellida / Trichocephalida
        "trichuris", "trichinella", "capillaria", "dioctophyme", "soboliphyme",
        "anatrichosoma", "eucoleus", "aonchotheca", "calodium", "baruscapillaria",
        "paracapillaria", "pseudocapillaria",
        # Mermithida
        "mermis", "romanomermis", "thaumamermis", "octomyomermis", "gastromermis",
        "amphimermis", "agameris", "strelkovimermis", "isomermis",
        # Dorylaimida
        "dorylaimus", "xiphinema", "longidorus", "paralongidorus", "trichodorus",
        "paratrichodorus", "mesodorylaimus", "aprorcelaimus", "nygolaimus",
        # Mononchida
        "mononchus", "prionchulus", "mylonchulus", "anatonchus", "clarkus",
        "iadonchus", "sporonchulus"
    },
    "clado_2": {
        # Triplonchida
        "tobrilus", "tripyla", "trischistoma", "prismatolaimus", "campydora",
        # Enoplida
        "enoplus", "ironus", "alaimus", "bathyodontus", "metoncholaimus",
        "oncholaimus", "adoncholaimus", "anoplostoma", "anticoma", "leptosomatum",
        "thoracostoma", "phanoderma", "oxydiras", "cryptonchus"
    },
    "clado_3": {
        # Ascaridida
        "ascaris", "parascaris", "toxocara", "toxascaris", "baylisascaris",
        "anisakis", "pseudoterranova", "contracaecum", "hysterothylacium",
        "ascaridia", "heterakis", "subulura", "cucullanus", "seuratoid",
        "paraspidodera", "raillietnema",
        # Spirurida
        "brugia", "wuchereria", "onchocerca", "dirofilaria", "loa", "dracunculus",
        "mansonella", "thelazia", "gongylonema", "spirocerca", "habronema",
        "physaloptera", "setaria", "elaeophora", "litomosoides", "acanthocheilonema",
        "dipetalonema", "cercopithifilaria", "gnathostoma", "dracunculus",
        "paraquimperia", "rhabdochona", "camallanus", "procamallanus", "philometra",
        # Oxyurida
        "enterobius", "passalurus", "syphacia", "aspiculuris", "oxyuris",
        "skrjabinema", "tachygonetria", "alectoris",
        # Rhigonematida
        "rhigonema", "dudekemia", "heth", "ichthyocephalus", "ransomnematoidea"
    },
    "clado_4": {
        # Tylenchida
        "meloidogyne", "heterodera", "globodera", "pratylenchus", "radopholus",
        "ditylenchus", "anguina", "rotylenchulus", "helicotylenchus", "nacobbus",
        "tylenchorhynchus", "belonolaimus", "hoplolaimus", "mesocriconema",
        "criconemoides", "scutellonema", "paratylenchus", "hemicycliophora",
        "subanguina", "rotlyenchus", "hirschmanniella",
        # Aphelenchida
        "bursaphelenchus", "aphelenchoides", "aphelenchus", "parasitaphelenchus",
        "securatinema", "laimaphelenchus",
        # Strongyloides & Steinernema
        "strongyloides", "parastrongyloides", "steinernema", "neosteinernema",
        # Cephalobidae & Panagrolaimidae
        "panagrolaimus", "halicephalobus", "cephalobus", "acrobeloides", "acrobeles",
        "chiloplacus", "eucephalobus"
    },
    "clado_5": {
        # Rhabditina
        "caenorhabditis", "pristionchus", "oscheius", "rhabditis", "pelodera",
        "diploscapter", "cruznema", "mesorhabditis", "poikilolaimus", "turbatrix",
        "panagrellus", "halorhabditis", "pararhabditis", "teratorhabditis",
        # Strongylida
        "haemonchus", "ostertagia", "teladorsagia", "cooperia", "trichostrongylus",
        "nematodirus", "dictyocaulus", "heligmosomoides", "nippostrongylus",
        "ancylostoma", "necator", "uncinaria", "bunostomum", "oesophagostomum",
        "chabertia", "syngamus", "metastrongylus", "angiostrongylus", "aelurostrongylus",
        "crenosoma", "cyathostomum", "cylicocyclus", "cylicostephanus", "strongylus",
        "triodontophorus", "coronostoma", "hyostrongylus", "graphidium",
        "amidostomum", "epomidiostomum", "ollulanus",
        # Heterorhabditis
        "heterorhabditis",
        # Diplogasterida
        "diplogaster", "diplogasteroides", "koerneria", "allodiplogaster", "mononchoides",
        "micoletzkya", "fictor", "neodiplogaster", "paroigolaimella"
    },
    "clado_C": {
        # Chromadorida, Desmodorida, Monhysterida, Araeolaimida, Plectida, Desmoscolecida
        "daptonema", "sphaerolaimus", "monhystera", "geomonhystera", "halomonhystera",
        "theristus", "chromadora", "euchromadora", "dichromadora", "neochromadora",
        "cyatholaimus", "desmodora", "prodesmodora", "laxus", "nudora", "monoposthia",
        "sabatieria", "setosabatieria", "ascolaimus", "axonolaimus", "odontophora",
        "plectus", "tylocephalus", "anaplectus", "teratocephalus", "leptolaimus",
        "tricoma", "cyartonema", "gammanema", "desmolaimus", "terschellingia",
        "aponema", "microlaimus", "molgolaimus", "chromaspirina", "ptycolaimellus",
        "ptycholaimellus", "eubostrichus", "catanema", "leptonemella", "pomponema"
    }
}


def clean_scientific_name(name):
    """Limpia el nombre científico quitando caracteres no alfanuméricos sobrantes."""
    if not name:
        return ""
    name = re.sub(r"\[|\]|\(|\)|'|\"", "", str(name).strip())
    name = " ".join(name.split())
    return name


def normalize_species_name(name):
    """
    Normaliza el nombre de la especie agrupando todas las denominaciones informales
    del tipo '<Género> sp. [cepa/aislado]' en '<Género> sp.'
    Ejemplo: 'Trichinella sp. T6', 'Trichinella sp. T8' -> 'Trichinella sp.'
             'Caenorhabditis sp. 66 MR-2025' -> 'Caenorhabditis sp.'
             'Panagrolaimus sp. ES5' -> 'Panagrolaimus sp.'
    Las especies con epíteto binomial formal (ej. 'Trichinella spiralis') se preservan intactas.
    """
    if not name:
        return ""
    cleaned = clean_scientific_name(name)
    match = re.match(r"^([A-Z][a-zA-Z]+)\s+(sp\.?|cf\.?|aff\.?)(?:\s+.*)?$", cleaned, re.IGNORECASE)
    if match:
        genus = match.group(1).capitalize()
        return f"{genus} sp."
    return cleaned


def get_genus(name):
    """Extrae el género a partir del nombre científico."""
    cleaned = clean_scientific_name(name)
    parts = cleaned.split()
    if not parts:
        return ""
    return parts[0].strip().lower()


def load_taxonomy_cache(cache_path=None):
    """Carga la caché local de taxonomía."""
    p = cache_path or DEFAULT_TAXONOMY_CACHE
    if os.path.isfile(p):
        try:
            with open(p, "r", encoding="utf-8") as f:
                return json.load(f)
        except Exception:
            return {}
    return {}


def save_taxonomy_cache(cache_dict, cache_path=None):
    """Guarda la caché local de taxonomía."""
    p = cache_path or DEFAULT_TAXONOMY_CACHE
    os.makedirs(os.path.dirname(os.path.abspath(p)), exist_ok=True)
    try:
        with open(p, "w", encoding="utf-8") as f:
            json.dump(cache_dict, f, indent=2, ensure_ascii=False)
    except Exception as e:
        print(f"[AVISO TAXONOMÍA] No se pudo guardar caché: {e}", file=sys.stderr)


def fetch_ncbi_taxonomies(tax_ids, cache_path=None, email=None, api_key=None, verbose=True):
    """
    Descarga en lotes el linaje oficial de NCBI Taxonomy para una lista de TaxIDs.
    Utiliza y actualiza la caché local.
    """
    cache = load_taxonomy_cache(cache_path)
    clean_ids = set()
    for tid in tax_ids:
        s_tid = str(tid).strip()
        if s_tid and s_tid.isdigit() and s_tid not in cache:
            clean_ids.add(s_tid)

    if not clean_ids:
        return cache

    id_list = sorted(list(clean_ids))
    if verbose:
        print(f"[NCBI TAXONOMY] Resolviendo {len(id_list)} TaxIDs no cacheados vía NCBI Taxonomy...", flush=True)

    batch_size = 150
    efetch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

    for i in range(0, len(id_list), batch_size):
        chunk = id_list[i : i + batch_size]
        params = {
            "db": "taxonomy",
            "id": ",".join(chunk),
            "retmode": "xml"
        }
        if email:
            params["email"] = email
        if api_key:
            params["api_key"] = api_key

        req = urllib.request.Request(
            efetch_url + "?" + urllib.parse.urlencode(params),
            headers={"User-Agent": "MitoTaxonomyResolver/1.0"}
        )

        for attempt in range(1, 3):
            try:
                with urllib.request.urlopen(req, timeout=20) as resp:
                    xml_bytes = resp.read()
                    root = ET.fromstring(xml_bytes)
                    for taxon in root.findall(".//Taxon"):
                        t_id = taxon.findtext("TaxId")
                        sci_name = taxon.findtext("ScientificName")
                        lineage = taxon.findtext("Lineage")
                        if t_id and lineage:
                            cache[t_id] = {
                                "scientific_name": sci_name or "",
                                "lineage": lineage
                            }
                break
            except Exception as e:
                if attempt == 2 and verbose:
                    print(f"  [AVISO TAXONOMÍA] Falló bloque {chunk[:3]}...: {e}", file=sys.stderr)
                time.sleep(1)

        time.sleep(0.35 if api_key else 0.6)

    save_taxonomy_cache(cache, cache_path)
    if verbose:
        print(f"[NCBI TAXONOMY] Caché actualizada. Total entradas: {len(cache)}.", flush=True)
    return cache


def classify_by_ncbi_lineage(lineage_str, scientific_name=""):
    """
    Clasifica en los 5 clados de Blaxter et al. 1998 a partir de la cadena de linaje oficial de NCBI.
    Retorna tupla: (clado_id, razon_linaje)
    """
    if not lineage_str:
        return None, "sin_linaje"

    lineage_lower = lineage_str.lower()

    # ──────────────────────────────────────────────────────────────────────────
    # Clado I: Dorylaimia (Trichinellida, Mermithida, Dorylaimida, Mononchida)
    # ──────────────────────────────────────────────────────────────────────────
    if "dorylaimia" in lineage_lower:
        return "clado_1", "ncbi_lineage:Dorylaimia"
    if any(k in lineage_lower for k in ["trichinellida", "trichocephalida", "mermithida", "dorylaimida", "mononchida", "dioctophymatida", "isolaimida"]):
        return "clado_1", "ncbi_lineage:orden_clado_1"

    # ──────────────────────────────────────────────────────────────────────────
    # Clado II: Enoplia (Triplonchida, Enoplida, Ironida, Alaimida)
    # ──────────────────────────────────────────────────────────────────────────
    if "enoplia" in lineage_lower:
        return "clado_2", "ncbi_lineage:Enoplia"
    if any(k in lineage_lower for k in ["triplonchida", "enoplida", "ironida", "alaimida"]):
        return "clado_2", "ncbi_lineage:orden_clado_2"

    # ──────────────────────────────────────────────────────────────────────────
    # Clado III: Spirurina (Ascaridida, Spirurida, Oxyurida, Rhigonematida)
    # ──────────────────────────────────────────────────────────────────────────
    if "spirurina" in lineage_lower:
        return "clado_3", "ncbi_lineage:Spirurina"
    if any(k in lineage_lower for k in [
        "ascaridomorpha", "spiruromorpha", "oxyuridomorpha", "rhigonematomorpha",
        "filarioidea", "ascaridoidea", "oxyuroidea", "dracunculoidea", "camallanoidea",
        "gnathostomatidae", "physalopteroidea", "thelazioidea"
    ]):
        return "clado_3", "ncbi_lineage:infraorden_clado_3"

    # ──────────────────────────────────────────────────────────────────────────
    # Clado IV: Tylenchina (Tylenchomorpha, Cephalobomorpha, Panagrolaimomorpha)
    # ──────────────────────────────────────────────────────────────────────────
    if "tylenchina" in lineage_lower:
        return "clado_4", "ncbi_lineage:Tylenchina"
    if any(k in lineage_lower for k in [
        "tylenchomorpha", "cephalobomorpha", "panagrolaimomorpha", "drilonematomorpha",
        "tylenchoidea", "aphelenchoidea", "criconematoidea", "sphaerularioidea",
        "anguinidae", "meloidogynidae", "heteroderidae", "pratylenchidae",
        "strongyloididae", "steinernematidae", "cephalobidae", "panagrolaimidae"
    ]):
        return "clado_4", "ncbi_lineage:infraorden_clado_4"

    # ──────────────────────────────────────────────────────────────────────────
    # Clado V: Rhabditina (Rhabditomorpha, Diplogasteromorpha, Strongylida, Heterorhabditis)
    # ──────────────────────────────────────────────────────────────────────────
    if "rhabditina" in lineage_lower:
        return "clado_5", "ncbi_lineage:Rhabditina"
    if any(k in lineage_lower for k in [
        "rhabditomorpha", "diplogasteromorpha", "rhabditoidea", "rhabditidae",
        "strongyloidea", "trichostrongyloidea", "ancylostomatoidea", "metastrongyloidea",
        "heterorhabditoidea", "heterorhabditidae", "diplogasteroidea", "diplogasteridae",
        "neodiplogasteridae", "bunonematidae"
    ]):
        return "clado_5", "ncbi_lineage:infraorden_clado_5"

    # ──────────────────────────────────────────────────────────────────────────
    # Clado C: Chromadoria basal marino (Chromadorida, Desmodorida, Monhysterida,
    #          Araeolaimida, Plectida, Desmoscolecida)
    # ──────────────────────────────────────────────────────────────────────────
    if any(k in lineage_lower for k in [
        "chromadorida", "desmodorida", "desmoscolecida", "monhysterida", "monhysterina",
        "araeolaimida", "plectida", "plectoidea", "xyalidae", "sphaerolaimidae",
        "desmodoridae", "chromadoridae", "comesomatidae", "axonolaimidae",
        "leptolaimidae", "linhomoeidae", "cyatholaimidae", "selachinematidae",
        "microlaimidae"
    ]):
        return "clado_C", "ncbi_lineage:orden_clado_C"
    if "chromadorea" in lineage_lower and not any(x in lineage_lower for x in ["rhabditina", "spirurina", "tylenchina"]):
        return "clado_C", "ncbi_lineage:Chromadorea_basal"

    return None, "ncbi_lineage_no_determinado"


def classify_nematode(name, tax_id=None, cache=None, default="clado_desconocido"):
    """
    Clasificador jerárquico unificado:
    1. Si se dispone de TaxID y está en la caché de NCBI Taxonomy, clasifica por linaje oficial de NCBI.
    2. Si falla o no hay TaxID, clasifica por género / heurística en el diccionario extendido CLADE_GENERA.
    """
    sci_name = clean_scientific_name(name)

    # 1. Intento por linaje oficial de NCBI Taxonomy
    if tax_id:
        s_tid = str(tax_id).strip()
        if cache and s_tid in cache:
            lineage = cache[s_tid].get("lineage", "")
            clade, reason = classify_by_ncbi_lineage(lineage, sci_name)
            if clade:
                return clade, reason

    # 2. Intento por género / diccionario offline
    genus = get_genus(sci_name)
    for clade_id, genera_set in CLADE_GENERA.items():
        if genus in genera_set:
            return clade_id, f"genero:{genus}"

    # 3. Búsqueda por subcadenas directas en el nombre
    name_lower = sci_name.lower()
    if any(k in name_lower for k in ["trichocephal", "trichinell", "mermith", "dorylaim", "mononchid", "trichur"]):
        return "clado_1", "nombre:clado_1"
    if any(k in name_lower for k in ["triplonchid", "enoplid", "enoplia"]):
        return "clado_2", "nombre:clado_2"
    if any(k in name_lower for k in ["chromador", "desmodor", "monhyster", "araeolaim", "plectid", "desmoscolec", "daptonema", "sphaerolaim", "sabatieria", "nudora"]):
        return "clado_C", "nombre:clado_C"
    if any(k in name_lower for k in ["ascarid", "spirurid", "oxyurid", "rhigonemat", "filarioidea", "dirofilar"]):
        return "clado_3", "nombre:clado_3"
    if any(k in name_lower for k in ["tylenchid", "aphelenchid", "strongyloid", "steinernemat", "cephalob", "panagrolaim", "pratylench"]):
        return "clado_4", "nombre:clado_4"
    if any(k in name_lower for k in ["rhabdit", "strongylid", "heterorhabdit", "diplogaster", "caenorhabditis"]):
        return "clado_5", "nombre:clado_5"

    return default, f"genero_no_mapeado:{genus}"


if __name__ == "__main__":
    test_cases = [
        ("Trichuris muris", 68888),
        ("Enoplus brevis", None),
        ("Ascaris suum", 6253),
        ("Meloidogyne incognita", 6306),
        ("Caenorhabditis elegans", 6239),
        ("Daptonema setosum", 320139),
        ("Ditylenchus destructor", 166010)
    ]
    print("Probando clasificador taxonómico:")
    for name, tid in test_cases:
        c, r = classify_nematode(name, tax_id=tid)
        print(f"  - {name} (TaxID {tid}) -> {c} ({r})")
