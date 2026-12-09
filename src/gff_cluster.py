from pathlib import Path
import pandas as pd

from pathlib import Path
import pandas as pd


def parse_gff3_coordinates(gff_path: str, target_protein_ids: set) -> pd.DataFrame:
    """
    Lee un archivo .gff / .gff3 y extrae cromosoma, inicio, fin y hebra (+/-)
    para los IDs de proteínas que sobrevivieron a HMMER y BLASTp.
    """
    gff_file = Path(gff_path)
    if not gff_file.exists():
        raise FileNotFoundError(f"No se encontró el archivo GFF3: {gff_path}")

    target_set = {str(x).strip() for x in target_protein_ids if str(x).strip()}
    if not target_set:
        return pd.DataFrame(
            columns=["protein_id", "gene_id", "cromosoma", "inicio", "fin", "hebra"]
        )

    records = {}
    with open(gff_file, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 9:
                continue

            seqid, _, feature_type, start, end, _, strand, _, attributes = parts
            if feature_type not in ("CDS", "mRNA", "gene"):
                continue

            # Parsear atributos clave=valor de forma insensible a mayúsculas en la clave
            attr_dict = {}
            for item in attributes.split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    attr_dict[k.strip().lower()] = v.strip().strip('"').strip("'")

            # Claves habituales en NCBI, GFF3 estándar y GWH (NGDC)
            candidate_keys = (
                "protein_accession",
                "protein_id",
                "id",
                "name",
                "parent_accession",
                "parent",
                "transcript_id",
                "gene_id",
            )

            matched_id = None
            for key in candidate_keys:
                raw_val = attr_dict.get(key, "")
                if not raw_val:
                    continue
                for token in raw_val.split(","):
                    token = token.strip()
                    clean_token = (
                        token.replace("cds-", "")
                        .replace("rna-", "")
                        .replace("gene-", "")
                    )
                    if token in target_set:
                        matched_id = token
                        break
                    if clean_token in target_set:
                        matched_id = clean_token
                        break
                if matched_id:
                    break

            if matched_id:
                s_val = int(start)
                e_val = int(end)
                start_int = min(s_val, e_val)
                end_int = max(s_val, e_val)

                gene_id = (
                    attr_dict.get("gene")
                    or attr_dict.get("locus_tag")
                    or attr_dict.get("gene_id")
                    or attr_dict.get("parent_accession")
                    or attr_dict.get("parent")
                    or matched_id
                )

                if matched_id not in records:
                    records[matched_id] = {
                        "protein_id": matched_id,
                        "gene_id": gene_id,
                        "cromosoma": seqid,
                        "inicio": start_int,
                        "fin": end_int,
                        "hebra": strand,
                    }
                else:
                    records[matched_id]["inicio"] = min(
                        records[matched_id]["inicio"], start_int
                    )
                    records[matched_id]["fin"] = max(
                        records[matched_id]["fin"], end_int
                    )
                    if gene_id != matched_id:
                        records[matched_id]["gene_id"] = gene_id

    if not records:
        return pd.DataFrame(
            columns=["protein_id", "gene_id", "cromosoma", "inicio", "fin", "hebra"]
        )

    return pd.DataFrame(list(records.values()))
    
def find_biosynthetic_clusters(
    gff_path: str,
    df_candidates: pd.DataFrame,
    max_distance_bp: int = 150000
) -> list:
    """
    Agrupa genes candidatos colocalizados dentro de una ventana máxima (150 kb)
    y valida la co-ocurrencia obligatoria de TPS/OSC + CYP.
    """
    if df_candidates.empty:
        return []

    target_ids = set(df_candidates["protein_id"].tolist())
    df_coords = parse_gff3_coordinates(gff_path, target_ids)

    if df_coords.empty:
        return []

    # Cruzar coordenadas genómicas con la anotación funcional (tipo, subfamilia, identidad)
    df_merged = pd.merge(
        df_coords,
        df_candidates,
        on="protein_id",
        how="inner"
    )

    # Agrupar las isoformas que pertenecen al mismo gen
    genes_unicos = []

    for (gene_id, cromosoma), grupo_gen in df_merged.groupby(
        ["gene_id", "cromosoma"]
    ):
        mejor = grupo_gen.loc[
            grupo_gen["identidad"].idxmax()
        ].copy()

        # Conservar todas las proteínas asociadas al gen
        mejor["isoformas"] = grupo_gen[
            ["protein_id", "subfamilia", "identidad"]
        ].to_dict("records")

        # Unir las coordenadas de las isoformas
        mejor["inicio"] = grupo_gen["inicio"].min()
        mejor["fin"] = grupo_gen["fin"].max()

        genes_unicos.append(mejor)

    df_merged = pd.DataFrame(genes_unicos)

    df_merged = df_merged.sort_values(
        by=["cromosoma", "inicio"]
    ).reset_index(drop=True)

    clusters_validos = []
    cluster_counter = 1

    # Agrupar por cromosoma/scaffold
    for cromosoma, grupo in df_merged.groupby("cromosoma"):
        grupo = grupo.sort_values("inicio").reset_index(drop=True)
        current_group = [grupo.iloc[0].to_dict()]

        for i in range(1, len(grupo)):
            gen_actual = grupo.iloc[i].to_dict()
            gen_anterior = current_group[-1]

            # Calcular distancia intergénica entre el fin del gen anterior y el inicio del actual
            distancia = gen_actual["inicio"] - gen_anterior["fin"]

            if distancia <= max_distance_bp:
                current_group.append(gen_actual)
            else:
                # Evaluar si el grupo cerrado cumple con co-ocurrencia TPS + CYP
                cluster_obj = _validate_and_format_cluster(current_group, cromosoma, cluster_counter)
                if cluster_obj:
                    clusters_validos.append(cluster_obj)
                    cluster_counter += 1
                current_group = [gen_actual]

        # Evaluar el último grupo del cromosoma
        cluster_obj = _validate_and_format_cluster(current_group, cromosoma, cluster_counter)
        if cluster_obj:
            clusters_validos.append(cluster_obj)
            cluster_counter += 1

    return clusters_validos


def _validate_and_format_cluster(genes_list: list, cromosoma: str, cluster_num: int) -> dict | None:
    """
    Verifica co-ocurrencia obligatoria (al menos 1 TPS/OSC y 1 CYP)
    y formatea el diccionario exactamente como lo espera Streamlit / pyGenomeViz.
    """
    tipos_presentes = {g["categoria"] for g in genes_list}

    if not (tipos_presentes.intersection({"TPS", "OSC"}) and "CYP" in tipos_presentes):
        return None

    inicio_cluster = min(g["inicio"] for g in genes_list)
    fin_cluster = max(g["fin"] for g in genes_list)
    tamano_kb = round((fin_cluster - inicio_cluster) / 1000.0, 2)

    # Determinar firma enzimática predominante
    clases = [g.get("clase_quimica", "Terpenoides") for g in genes_list]
    clase_dominante = max(set(clases), key=clases.count)

    genes_formateados = []
    for g in genes_list:
        genes_formateados.append({
            "gene_id": g.get("gene_id", g["protein_id"]),
            "protein_id": g["protein_id"],
            "tipo": g["categoria"],
            "subfamilia": g.get("subfamilia", g["categoria"]),
            "inicio": int(g["inicio"]),
            "fin": int(g["fin"]),
            "hebra": g["hebra"],
            "identidad_blast": round(float(g.get("identidad", 0.0)), 1),
            "isoformas": g.get("isoformas", [])
        })

    return {
        "cluster_id": f"BGC #{cluster_num}",
        "cromosoma": cromosoma,
        "inicio": int(inicio_cluster),
        "fin": int(fin_cluster),
        "tamano_kb": tamano_kb,
        "firma_enzimatica": f"Clúster co-localizado característico de {clase_dominante}",
        "clase_dominante": clase_dominante,
        "genes": genes_formateados
    }


if __name__ == "__main__":
    print("Módulo gff_cluster listo para pruebas.")