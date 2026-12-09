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

def evaluate_bioinsecticide_potential(
    hmmer_res: dict,
    df_blast: pd.DataFrame,
    clusters: list
) -> dict:
    """
    Calcula el puntaje de potencial bioinsecticida (0-100%), predice la clase química
    y determina el mecanismo de acción biológico estimado.
    """
    total_tps = len(hmmer_res.get("TPS", []))
    total_osc = len(hmmer_res.get("OSC", []))
    total_cyp = len(hmmer_res.get("CYP", []))
    total_enzimas = total_tps + total_osc + total_cyp

    # Caso 1: No se encontraron clústeres colocalizados (ej. Control negativo Arabidopsis)
    if not clusters:
        puntaje_basal = min(25, total_enzimas // 5)
        return {
            "potencial_porcentaje": puntaje_basal,
            "nivel_riesgo_etiqueta": "POTENCIAL BIOINSECTICIDA BAJO (METABOLISMO BASAL)",
            "clase_compuesto": "Terpenos volátiles basales / No especializados",
            "mecanismo_accion": "Defensa general vegetal (sin clúster especializado detectado)",
            "nivel_confianza": "BAJO (Ausencia de co-localización TPS + CYP en ventana < 150 kb)"
        }

    # Caso 2: Se detectaron uno o más BGCs especializados
    # Seleccionar el clúster con mayor número de genes y mayor identidad promedio
    mejor_cluster = max(
        clusters,
        key=lambda c: (len(c["genes"]), sum(g["identidad_blast"] for g in c["genes"]) / len(c["genes"]))
    )

    identidades = [g["identidad_blast"] for g in mejor_cluster["genes"] if g["identidad_blast"] > 0]
    identidad_promedio = sum(identidades) / len(identidades) if identidades else 40.0

    # Cálculo ponderado del porcentaje (0 a 100)
    score_cluster = 35.0 + (10.0 if len(mejor_cluster["genes"]) >= 3 else 5.0)
    score_homologia = min(45.0, (identidad_promedio / 100.0) * 45.0)
    score_repertorio = min(10.0, (total_enzimas / 100.0) * 10.0)
    
    potencial_total = int(round(min(99.0, score_cluster + score_homologia + score_repertorio)))

    # Determinar etiqueta de potencial
    if potencial_total >= 70:
        etiqueta = "POTENCIAL BIOINSECTICIDA ALTO"
    elif potencial_total >= 45:
        etiqueta = "POTENCIAL BIOINSECTICIDA MODERADO"
    else:
        etiqueta = "POTENCIAL BIOINSECTICIDA BAJO"

    # Asignar clase química y mecanismo de acción según el clúster dominante
    clase_raw = mejor_cluster.get("clase_dominante", "Triterpenoides Limonoides")
    info_bio = MECANISMOS_ACCION.get(
        clase_raw,
        {
            "clase_compuesto": f"Terpenoides especializados ({clase_raw})",
            "mecanismo": "Acción repelente, antialimentaria o neurotóxica en insectos"
        }
    )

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