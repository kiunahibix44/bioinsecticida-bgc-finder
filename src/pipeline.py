from pathlib import Path
import pandas as pd

from src.hmmer_runner import run_hmmer_filter
from src.blast_runner import run_blast_filter
from src.gff_cluster import find_biosynthetic_clusters
from src.scorer import evaluate_bioinsecticide_potential


def _normalizar_subfamilia(fila: pd.Series) -> str:
    """
    Normaliza la subfamilia según la categoría enzimática (TPS, OSC, CYP)
    para evitar que oxidoescualeno ciclasas o citocromos hereden etiquetas TPS-*.
    """
    categoria = str(fila.get("categoria", "")).strip().upper()
    subfamilia = str(fila.get("subfamilia", "") or "").strip()
    sub_upper = subfamilia.upper()

    if categoria == "OSC":
        if not subfamilia or sub_upper.startswith("TPS") or sub_upper in {"N/A", "DESCONOCIDA", "NONE", "NAN"}:
            return "OSC / Triterpenoides"
        return subfamilia

    if categoria == "CYP":
        if not subfamilia or sub_upper.startswith("TPS") or sub_upper in {"N/A", "DESCONOCIDA", "NONE", "NAN"}:
            return "CYP (no especificado)"
        return subfamilia

    if not subfamilia or sub_upper in {"N/A", "DESCONOCIDA", "NONE", "NAN"}:
        return "TPS (no especificada)"
    return subfamilia


def run_pipeline(
    faa_path: str,
    gff_path: str,
    especie: str = "Especie Analizada",
    evalue_cutoff: float = 1e-5,
    identity_cutoff: float = 65.0,
    max_distance_bp: int = 150000,
) -> dict:
    """
    Ejecuta el flujo bioinformático completo (HMMER -> BLASTp -> Colocalización GFF3 -> Scoring)
    y retorna el diccionario estructurado para la interfaz en Streamlit.
    """
    # Paso 1: Identificación de proteínas candidatas mediante HMMER
    hmmer_res = run_hmmer_filter(
        faa_path=faa_path,
        evalue_cutoff=evalue_cutoff,
    )

    tps_ids = hmmer_res.get("TPS", [])
    osc_ids = hmmer_res.get("OSC", [])
    cyp_ids = hmmer_res.get("CYP", [])

    if not tps_ids and not osc_ids and not cyp_ids:
        raise ValueError(
            "HMMER no encontró proteínas candidatas TPS, OSC o CYP "
            "en el proteoma proporcionado."
        )

    todos_candidatos = list(set(tps_ids + osc_ids + cyp_ids))

    cat_map = {}
    for pid in tps_ids:
        cat_map[pid] = "TPS"
    for pid in osc_ids:
        cat_map[pid] = "OSC"
    for pid in cyp_ids:
        cat_map[pid] = "CYP"

    # Paso 2: Filtro de Homología Funcional (BLASTp con umbral base 38% y calibración por rol)
    df_blast = run_blast_filter(
        faa_path=faa_path,
        candidate_ids=todos_candidatos,
        identity_cutoff=38.0,
        evalue_cutoff=evalue_cutoff,
    )

    if df_blast is not None and not df_blast.empty:
        df_blast = df_blast.copy()
        df_blast["categoria"] = df_blast["protein_id"].map(cat_map).fillna("TPS")
        # Umbral asimétrico: Enzima ancla TPS/OSC exige >= identity_cutoff (65%), CYP decorador >= 38%
        df_blast = df_blast[
            (
                (df_blast["categoria"].isin(["TPS", "OSC"]))
                & (df_blast["identidad"] >= identity_cutoff)
            )
            | (
                (df_blast["categoria"] == "CYP")
                & (df_blast["identidad"] >= 38.0)
            )
        ].copy()

        if not df_blast.empty:
            df_blast["subfamilia"] = df_blast.apply(_normalizar_subfamilia, axis=1)
    else:
        df_blast = pd.DataFrame(columns=["protein_id", "identidad", "subfamilia", "categoria"])

    # Paso 3: Colocalización Espacial en .gff3 (Ventana <= 150 kb y co-ocurrencia TPS + CYP)
    clusters = find_biosynthetic_clusters(
        gff_path=gff_path,
        df_candidates=df_blast,
        max_distance_bp=max_distance_bp,
    )

    # Paso 4: Evaluación de Potencial Bioinsecticida
    evaluacion = evaluate_bioinsecticide_potential(hmmer_res, df_blast, clusters)

    def resumen_categoria(df: pd.DataFrame) -> dict:
        if df.empty:
            return {
                "conteo": 0,
                "coincidencia_ruta": 0.0,
                "subfamilia_dominante": "N/A",
            }
        subfamilia = (
            df["subfamilia"].mode().iloc[0]
            if "subfamilia" in df.columns and not df["subfamilia"].dropna().empty
            else "N/A"
        )
        return {
            "conteo": len(df),
            "coincidencia_ruta": round(float(df["identidad"].mean()), 1),
            "subfamilia_dominante": subfamilia,
        }

    df_tps = df_blast[df_blast["categoria"] == "TPS"] if not df_blast.empty else pd.DataFrame()
    df_osc = df_blast[df_blast["categoria"] == "OSC"] if not df_blast.empty else pd.DataFrame()
    df_cyp = df_blast[df_blast["categoria"] == "CYP"] if not df_blast.empty else pd.DataFrame()

    return {
        "metadata": {
            "especie": especie,
            "archivo_faa": Path(faa_path).name,
            "estado": "COMPLETADO",
            "total_bgcs": len(clusters),
        },
        "resumen_enzimas": {
            "TPS": resumen_categoria(df_tps),
            "OSC": resumen_categoria(df_osc),
            "CYP": resumen_categoria(df_cyp),
        },
        "clusters": clusters,
        "evaluacion": evaluacion,
    }


if __name__ == "__main__":
    print("Orquestador pipeline listo.")