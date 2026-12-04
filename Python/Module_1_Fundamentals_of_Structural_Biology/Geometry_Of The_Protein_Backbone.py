## Geometría del esqueleto de la proteína

## Bloque 1: Carga de datos y jerarquía estrucural

import os # Acceso módulo os-interfaz Python-interactuar SO
import numpy as np 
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

## Bloque 2: Procesamiento, filtrado y extración de coordenadas C_alfa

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

## Bloque 3: Cálculo vectorial de distancias y auditoria de continuidad

# 1. Convierte la lista de coordenadas en una matriz de Numpy (153 filas x 3 columnas)
coords = np.array(coordenadas_ca)

# 2. Calcular los vectores de desplazamiento (r_{i+1}-r_i) de forma vectorizada
diferencias = coords[1:]-coords[:-1]

# 3. Calcular la norma Euclidiana (distancia en Angstroms) para cada par consecutivo
distancias = np.linalg.norm(diferencias, axis=1)

# 4. Calcular si existe alguna ruptura geométrica
rupturas =[]
for i, dist in enumerate(distancias):
    if dist > 4.2:
        rupturas.append((numeros_residuo[i],numeros_residuo[i+1],round(float(dist),2)))

print(f"Distancia mínima: {distancias.min():.2f} Å | Máxima: {distancias.max():.2f} Å | Promedio: {distancias.mean():.2f} Å")
print(f"Rupturas detectadas (> 4.2 Å): {rupturas}")