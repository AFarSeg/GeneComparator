# Descarrega la seqüència de referència (RefSeq) d'un gen (NO MITOCONDRIAL) en diverses espècies.
# Arnau F. S.
import time
import zipfile
import requests


API_KEY = ""  # API de NCBI, la pots trobar a https://account.ncbi.nlm.nih.gov/settings/
URL_BASE = "https://api.ncbi.nlm.nih.gov/datasets/v2/gene"
FOLDER = "fasta_downloads"


def ncbi_get(route, params=None): # Fa una petició a NCBI
    # NCBI permet 5 peticions per segon sense clau i 10 amb clau
    time.sleep(0.1 if API_KEY else 0.2)
    headers = {"api-key": API_KEY} if API_KEY else {} # si no hi ha clau, no l'enviem
    ans = requests.get(f"{URL_BASE}/{route}", params = params, headers = headers, timeout = 60)
    ans.raise_for_status() # https://requests.readthedocs.io/en/latest/user/quickstart/#response-status-codes
    return ans


def ncbi_search_gene(gene, species_name):
    path = f"symbol/{gene}/taxon/{species_name}/dataset_report"
    req = ncbi_get(path).json().get("reports", [])
    genes = []
    for i in req:
        if "gene" in i:
            genes.append(i["gene"])
    filtered_genes = []
    for g in genes:
        taxname = g.get("taxname", "")
        if taxname.lower() == species_name.lower():
            filtered_genes.append(g)
    return filtered_genes


def download(gene_id, data_type, file_name):
    params = {"include_annotation_type": f"FASTA_{data_type}"} # Si data_type = CDS; "FASTA_CDS"
    content = ncbi_get(f"id/{gene_id}/download", params).content
    path = f"{FOLDER}/{file_name}_{data_type}.zip"
    with open(path, "wb") as f: # wb per a obtenir les dades en binari, no plain text
        f.write(content)
    fasta_path = f"ncbi_dataset/data/{data_type.lower()}.fna"
    records = []
    with zipfile.ZipFile(path) as p:
        try:
            text = p.read(fasta_path).decode() # Necessito el decode per a pasar de binari a string (again...)
            for block in text.split(">")[1:]: # tipic fasta
                header, *lines = block.splitlines()
                records.append((header, "".join(lines)))
        except KeyError: # per si no existeix el fitxer
            pass
    return records


def ref(gene_data, file_name):
    gene_id = gene_data["gene_id"]
    cds = []
    for r in download(gene_id, "CDS", file_name):
        if r[0][:3] == "NM_": # Es podira posar un "or XM_" per a trobar també no verificades si no es troben verificades, a l'hora de trobar prioritat s'hauria de canviar i afegir un modul que donés prioritat als que son NM_
            cds.append(r)
    if cds:
        def length(r):
            return len(r[1])
        choice = max(cds, key=length)
        return choice, "CDS"
    raise ValueError("No hi ha cap seqüència RefSeq adequada, segur que no és mitocondrial?") # except a get_seq


def process(gene, species_name, file_name):
    genes = ncbi_search_gene(gene, species_name)
    if not genes: # comprovem si la llista esta buida, en comptes d'utilitzar un if len(), pero serviria igual
        return {"estat": "sense_resultats"}
    if len(genes) > 1:  # no triem a cegues
        candidates = ", ".join(g["symbol"] for g in genes) # obtenim el simbol de cada gen
        return {"estat": "ambigu", "missatge": f"Candidats: {candidates}"}

    ref_result = ref(genes[0], file_name)
    header = ref_result[0][0]
    seq = ref_result[0][1]
    seq_type = ref_result[1]  # fatalissim pero funciona

    with open(f"{FOLDER}/{file_name}.fasta", "w") as f:
        f.write(f">{header}\n")
        for i in range(0, len(seq), 70):  # línies de 70 caràcters, com els fasta, que tenen salts de pagina
            f.write(seq[i:i + 70] + "\n")
    return {"estat": "descarregat", "gene_id": genes[0]["gene_id"],
            "simbol": genes[0]["symbol"], "acces": header.split()[0],
            "tipus": seq_type, "longitud": len(seq)}


def is_cached(file_name):
    try:
        with open(f"{FOLDER}/{file_name}.fasta"):
            return True
    except FileNotFoundError:
        return False


def get_seq(gene, species_list): # AKA: la funcio principal
    results = {}
    for species_name in species_list:
        file_name = f"{species_name}_{gene.upper()}".replace(" ", "_")
        if is_cached(file_name): # comprovem cache abans
            print(f"Avís: {file_name}.fasta ja existeix, no es descarrega")
            results[species_name] = {"estat": "en_cache"}
            continue
        try:
            result = process(gene, species_name, file_name)
        except (OSError, ValueError, KeyError, # literal tot
                zipfile.BadZipFile) as error: # OSError també inclou  errors de requests
            result = {"estat": "error", "missatge": str(error)}
        results[species_name] = result
        print(species_name, result["estat"], result.get("missatge", ""))
    return results


gene_name = input("Nom del gen (p. ex. GAPDH (NO GENS MITOCONDRIALS, podria no funcionar): ").strip()
species_input = input("Espècies, separades per comes (p. ex. Homo sapiens, Mus musculus): ")
species_names = [s.strip() for s in species_input.split(",") if s.strip()] # El segon s.strip per si hi han espais al principi i final
get_seq(gene_name, species_names)
print("Programa finalitzat")
