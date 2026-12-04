## Geometría del esqueleto de la proteína
import os # Acceso módulo os-interfaz Python-interactuar SO
from Bio.PDB import PDBList, PDBParser # Bio.PDB = módulo Biopython--Estructuras 3D macromoléculas
from Bio.SeqUtils import seq1

# 1.- Definir la carpeta del script para evitar guardar archivos en otros directorios
CARPETA_ACTUAL = os.path.dirname(os.path.abspath(__file__ ))

# 2. Descargar el archivo estructural de la mioglobina (1MBO)
pdbl = PDBList()
archivo_pdb = pdbl.retrieve_pdb_file("1MBO",pdir = CARPETA_ACTUAL,file_format="pdb",overwrite=True)

# 3. Parsear el archivo siguiendo la estructura SMCRA
parser = PDBParser(QUIET=True)
estructura = parser.get_structure("1MBO",archivo_pdb)

modelo = estructura[0]
cadena = modelo["A"]

# Listas para almacenar los datos limpios
secuencia_1letra = ""
coordenadas_ca =[]
numeros_residuo =[]

# Recorrer los 490 elementos de la cadena Alfa
for residuo in cadena:
    hetero_flag = residuo.id[0]

    # Filtro 1: "" indica aa estándar (descarta agua 'W' y heteroátomos 'H_...')
    # Filtro 2: Verificar que el C_alfa exista en el residuo
    if hetero_flag == " " and "CA" in residuo:
        secuencia_1letra += seq1(residuo.get_resname())
        coordenadas_ca.append(residuo["CA"].get_coord())
        numeros_residuo.append(residuo.id[1])

print (f"Cadena cargada con éxito. Total de elementos sin filtrar: {len(cadena)}")
print (f"Total de aminoácidos estándar filtrados: {len(coordenadas_ca)}")
print (f"Primeros 10 residuos: {secuencia_1letra[:10]}")
print (f"Coordenadas (x,y,z) del primer C_alfa: {coordenadas_ca[0]}")
