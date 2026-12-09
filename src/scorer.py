import pandas as pd

# Mapeo biológico basado en el anteproyecto
MECANISMOS_ACCION = {
    "Triterpenoides Limonoides": {
        "clase_compuesto": "Triterpenoides / Limonoides (Análogos de Azadiractina)",
        "mecanismo": "Disruptor alimentario y regulador de muda de insectos (Receptor de Ecdisona)"
    },
    "Monoterpenos Piretrinas": {
        "clase_compuesto": "Monoterpenos (Piretrinas / Linalool / Nepetalactona)",
        "mecanismo": "Neurotóxico rápido sobre canales de Na+ y receptores de octopamina"
    },
    "Sesquiterpenos": {
        "clase_compuesto": "Sesquiterpenos (Gosipol / Farneseno / Drimano)",
        "mecanismo": "Efecto antialimentario, repelente y citotóxico en larvas"
    }
}


def _resolver_info_bio(clase_raw: str) -> dict:
    if not clase_raw:
        return {
            "clase_compuesto": "Terpenoides especializados",
            "mecanismo": "Acción repelente, antialimentaria o neurotóxica en insectos"
        }
    if clase_raw in MECANISMOS_ACCION:
        return MECANISMOS_ACCION[clase_raw]

    texto = clase_raw.lower()
    if "limonoid" in texto or "triterpen" in texto or "azadiract" in texto:
        return MECANISMOS_ACCION["Triterpenoides Limonoides"]
    if "monoterpen" in texto or "piretrin" in texto:
        return MECANISMOS_ACCION["Monoterpenos Piretrinas"]
    if "sesquiterpen" in texto:
        return MECANISMOS_ACCION["Sesquiterpenos"]

    return {
        "clase_compuesto": f"Terpenoides especializados ({clase_raw})",
        "mecanismo": "Acción repelente, antialimentaria o neurotóxica en insectos"
    }


def evaluate_bioinsecticide_potential(
    hmmer_res: dict,
    df_blast: pd.DataFrame,
    clusters: list,
    min_blast_dispersos: int = 50,
    min_identidad_dispersos: float = 45.0,
) -> dict:
    """
    Calcula el puntaje de potencial bioinsecticida (0-100%), predice la clase química
    y determina el mecanismo de acción biológico estimado.
    """
    total_tps = len(hmmer_res.get("TPS", []))
    total_osc = len(hmmer_res.get("OSC", []))
    total_cyp = len(hmmer_res.get("CYP", []))
    total_enzimas = total_tps + total_osc + total_cyp

    n_blast = len(df_blast) if df_blast is not None and not df_blast.empty else 0
    identidad_blast_prom = (
        float(df_blast["identidad"].mean())
        if n_blast > 0 and "identidad" in df_blast.columns
        else 0.0
    )

    # Caso 1: No se encontraron clústeres colocalizados (< 150 kb)
    if not clusters:
        cumple_umbral_disperso = (
            n_blast >= min_blast_dispersos
            and identidad_blast_prom >= min_identidad_dispersos
            and (total_osc > 0 or total_tps > 0)
            and total_cyp > 0
        )

        if cumple_umbral_disperso:
            # Rango moderado-bajo acotado (26% a 42%) para repertorios amplios sin clúster compacto
            score_volumen = min(15.0, (n_blast / 150.0) * 15.0)
            score_identidad = min(12.0, ((identidad_blast_prom - min_identidad_dispersos) / 55.0) * 12.0 + 5.0)
            score_repertorio = min(10.0, total_enzimas / 25.0)
            puntaje_disperso = int(round(min(42.0, max(26.0, 20.0 + score_volumen + score_identidad + score_repertorio * 0.5))))

            return {
                "potencial_porcentaje": puntaje_disperso,
                "nivel_riesgo_etiqueta": "POTENCIAL BAJO-MODERADO (CANDIDATOS SIN CLÚSTER COMPACTO)",
                "clase_compuesto": "Candidatos terpénicos / oxidativos dispersos (sin BGC < 150 kb)",
                "mecanismo_accion": "Posible ruta dispersa o en distintos contigs/regiones; requiere revisión manual",
                "nivel_confianza": (
                    f"BAJO-MODERADO ({n_blast} candidatos BLASTp con {identidad_blast_prom:.1f}% ident. prom., "
                    f"umbral >= {min_blast_dispersos} hits y >= {min_identidad_dispersos:.0f}% ident., sin clúster < 150 kb)"
                )
            }

        # Control bajo / metabolismo basal (tope estricto en 25%)
        score_base_blast = min(12.0, (n_blast / max(1, min_blast_dispersos)) * 12.0)
        score_base_enz = min(13.0, total_enzimas / 15.0)
        puntaje_basal = int(round(min(25.0, score_base_blast + score_base_enz)))

        return {
            "potencial_porcentaje": puntaje_basal,
            "nivel_riesgo_etiqueta": "POTENCIAL BIOINSECTICIDA BAJO (METABOLISMO BASAL)",
            "clase_compuesto": "Terpenos volátiles basales / No especializados",
            "mecanismo_accion": "Defensa general vegetal (sin clúster especializado ni repertorio disperso umbral)",
            "nivel_confianza": (
                f"BAJO ({n_blast} candidatos BLASTp con {identidad_blast_prom:.1f}% ident. prom., "
                "sin clúster < 150 kb ni señal dispersa umbral)"
            )
        }

    # Caso 2: Se detectaron uno o más BGCs especializados
    mejor_cluster = max(
        clusters,
        key=lambda c: (
            len(c["genes"]),
            sum(g["identidad_blast"] for g in c["genes"]) / max(1, len(c["genes"]))
        )
    )

    identidades = [
        g["identidad_blast"]
        for g in mejor_cluster["genes"]
        if g.get("identidad_blast", 0) > 0
    ]
    identidad_promedio = sum(identidades) / len(identidades) if identidades else 40.0

    score_cluster = 35.0 + (10.0 if len(mejor_cluster["genes"]) >= 3 else 5.0)
    score_homologia = min(45.0, (identidad_promedio / 100.0) * 45.0)
    score_repertorio = min(10.0, (total_enzimas / 100.0) * 10.0)

    potencial_total = int(round(min(99.0, score_cluster + score_homologia + score_repertorio)))

    if potencial_total >= 70:
        etiqueta = "POTENCIAL BIOINSECTICIDA ALTO"
    elif potencial_total >= 45:
        etiqueta = "POTENCIAL BIOINSECTICIDA MODERADO"
    else:
        etiqueta = "POTENCIAL BIOINSECTICIDA BAJO"

    info_bio = _resolver_info_bio(mejor_cluster.get("clase_dominante", ""))

    confianza = (
        f"ALTO (BGC co-localizado en {mejor_cluster['cromosoma']} con homología promedio {identidad_promedio:.1f}%)"
        if identidad_promedio >= 60.0
        else f"MODERADO (BGC co-localizado con homología promedio {identidad_promedio:.1f}%)"
    )

    return {
        "potencial_porcentaje": potencial_total,
        "nivel_riesgo_etiqueta": etiqueta,
        "clase_compuesto": info_bio["clase_compuesto"],
        "mecanismo_accion": info_bio["mecanismo"],
        "nivel_confianza": confianza
    }


if __name__ == "__main__":
    print("Módulo scorer listo para pruebas.")