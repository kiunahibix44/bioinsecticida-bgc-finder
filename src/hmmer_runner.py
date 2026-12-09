import subprocess
from pathlib import Path
import pandas as pd

def run_hmmer_filter(faa_path: str, hmm_db_path: str = "databases/terpene_domains.hmm", evalue_cutoff: float = 1e-5) -> dict:
    """
    Ejecuta hmmsearch contra un archivo proteoma (.faa) usando perfiles Pfam
    y retorna las proteínas candidatas clasificadas en TPS o CYP.
    """
    faa_file = Path(faa_path)
    hmm_file = Path(hmm_db_path)
    
    if not faa_file.exists():
        raise FileNotFoundError(f"No se encontró el archivo proteoma: {faa_path}")
    if not hmm_file.exists():
        raise FileNotFoundError(f"No se encontró la base de datos HMM: {hmm_db_path}")

    # Archivo temporal donde HMMER guardará la tabla tabular de hits
    tblout_path = Path("data/temp_hmmer_results.tbl")
    tblout_path.parent.mkdir(parents=True, exist_ok=True)
    
    # Comando de HMMER
    cmd = [
        "hmmsearch",
        "--tblout", str(tblout_path),
        "-E", str(evalue_cutoff),
        "--cpu", "2",
        str(hmm_file),
        str(faa_file)
    ]
    
    # Ejecutar hmmsearch ocultando la salida larga de consola
    subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=True)
    
    # Parsear el archivo --tblout
    hits = []
    # Mapeo de accesiones Pfam a categorías biológicas del proyecto
    pfam_map = {
        "PF01397": "TPS",
        "PF03936": "TPS",
        "PF13243": "OSC",
        "PF13249": "OSC",
        "PF00067": "CYP"
    }
    
    with open(tblout_path, "r") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            protein_id = parts[0]
            # El accession de Pfam suele venir con versión (ej. PF01397.24), limpiamos el punto
            pfam_acc = parts[3].split(".")[0]
            e_value = float(parts[4])
            score = float(parts[5])
            
            categoria = pfam_map.get(pfam_acc, "OTRO")
            if categoria != "OTRO":
                hits.append({
                    "protein_id": protein_id,
                    "pfam_id": pfam_acc,
                    "categoria": categoria,
                    "e_value": e_value,
                    "score": score
                })
    
    # Limpiar archivo temporal
    if tblout_path.exists():
        tblout_path.unlink()
        
    df_hits = pd.DataFrame(hits)
    
    # Si no hubo coincidencias, retornar estructura vacía limpia
    if df_hits.empty:
        return {"TPS": [], "OSC": [], "CYP": [], "tabla_completa": df_hits}
    
    # Eliminar duplicados (una TPS suele hacer match tanto con N-terminal PF01397 como C-terminal PF03936)
    df_unique = df_hits.sort_values("e_value").drop_duplicates(subset=["protein_id", "categoria"])
    
    tps_ids = df_unique[df_unique["categoria"] == "TPS"]["protein_id"].tolist()
    osc_ids = df_unique[df_unique["categoria"] == "OSC"]["protein_id"].tolist()
    cyp_ids = df_unique[df_unique["categoria"] == "CYP"]["protein_id"].tolist()
    
    return {
    "TPS": tps_ids,
    "OSC": osc_ids,
    "CYP": cyp_ids,
    "tabla_completa": df_unique
}

# Bloque de prueba rápida si ejecutas este archivo directamente
if __name__ == "__main__":
    print("Módulo hmmer_runner listo para pruebas.")
