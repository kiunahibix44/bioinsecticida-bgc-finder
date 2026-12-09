import subprocess
from pathlib import Path
import pandas as pd
from Bio import SeqIO

def run_blast_filter(
    faa_path: str,
    candidate_ids: list,
    blast_db_path: str = "databases/terpene_refs_db",
    identity_cutoff: float = 60.0,
    evalue_cutoff: float = 1e-5
) -> pd.DataFrame:
    """
    Extrae las secuencias FASTA de los candidatos HMMER, ejecuta BLASTp contra
    la base de datos curada y filtra hits con identidad > 35%.
    """
    if not candidate_ids:
        return pd.DataFrame(columns=["protein_id", "ref_id", "subfamilia", "clase_quimica", "identidad", "e_value"])

    faa_file = Path(faa_path)
    if not faa_file.exists():
        raise FileNotFoundError(f"No se encontró el proteoma: {faa_path}")

    # 1. Extraer solo las secuencias candidatas a un FASTA temporal
    temp_query_faa = Path("data/temp_candidates.faa")
    candidate_set = set(candidate_ids)
    
    records_to_write = [
        record for record in SeqIO.parse(str(faa_file), "fasta")
        if record.id in candidate_set
    ]
    
    if not records_to_write:
        return pd.DataFrame(columns=["protein_id", "ref_id", "subfamilia", "clase_quimica", "identidad", "e_value"])
        
    SeqIO.write(records_to_write, str(temp_query_faa), "fasta")

    # 2. Ejecutar BLASTp en formato tabular (outfmt 6)
    temp_blast_out = Path("data/temp_blast_results.tsv")
    cmd = [
        "blastp",
        "-query", str(temp_query_faa),
        "-db", blast_db_path,
        "-out", str(temp_blast_out),
        "-evalue", str(evalue_cutoff),
        "-outfmt", "6 qseqid sseqid pident length evalue bitscore",
        "-max_target_seqs", "1",
        "-num_threads", "2"
    ]
    
    subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=True)

    # 3. Parsear resultados y aplicar filtro de identidad > 35%
    cols = ["protein_id", "sseqid", "identidad", "length", "e_value", "bitscore"]
    if not temp_blast_out.exists() or temp_blast_out.stat().st_size == 0:
        df_blast = pd.DataFrame(columns=cols)
    else:
        df_blast = pd.read_csv(temp_blast_out, sep="\t", names=cols)

    # Limpiar archivos temporales
    if temp_query_faa.exists():
        temp_query_faa.unlink()
    if temp_blast_out.exists():
        temp_blast_out.unlink()

    if df_blast.empty:
        return pd.DataFrame(columns=["protein_id", "ref_id", "subfamilia", "clase_quimica", "identidad", "e_value"])

    # Filtrar identidad > 35% y quedarse con el mejor hit por proteína
    df_filtered = df_blast[df_blast["identidad"] > identity_cutoff].copy()
    df_filtered = df_filtered.sort_values("bitscore", ascending=False).drop_duplicates(subset=["protein_id"])

    # Separar la etiqueta estructurada >ID|SUBFAMILIA|CLASE_QUIMICA
    def parse_subject(sseqid):
        parts = sseqid.split("|")
        ref_id = parts[0] if len(parts) > 0 else sseqid
        subfam = parts[1] if len(parts) > 1 else "Desconocida"
        clase = parts[2].replace("_", " ") if len(parts) > 2 else "Terpenoides"
        return pd.Series([ref_id, subfam, clase])

    df_filtered[["ref_id", "subfamilia", "clase_quimica"]] = df_filtered["sseqid"].apply(parse_subject)
    
    return df_filtered[["protein_id", "ref_id", "subfamilia", "clase_quimica", "identidad", "e_value"]]

if __name__ == "__main__":
    print("Módulo blast_runner listo para pruebas.")