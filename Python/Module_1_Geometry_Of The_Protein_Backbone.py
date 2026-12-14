## Geometría del esqueleto de la proteína

## Bloque 1: Carga de datos y jerarquía estrucural

import os # Acceso módulo os-interfaz Python-interactuar SO
import numpy as np
import subprocess  
from Bio.PDB import PDBList, PDBParser # Bio.PDB = módulo Biopython--Estructuras 3D macromoléculas
from Bio.SeqUtils import seq1

# 1.- Definir la carpeta del script para evitar guardar archivos en otros directorios
CARPETA_SCRIPT = os.path.dirname(os.path.abspath(__file__))
CARPETA_DATA = os.path.join(CARPETA_SCRIPT,"..","Data","ENT")
CARPETA_PYMOL = os.path.join(CARPETA_SCRIPT,"..","PyMOL")

# Si las carpetas no están creadas con este código se crean 
os.makedirs(CARPETA_DATA, exist_ok=True)
os.makedirs(CARPETA_PYMOL,exist_ok=True)
# 2. Descargar el archivo estructural de la mioglobina (1MBO)
pdbl = PDBList()
archivo_pdb = pdbl.retrieve_pdb_file("1MBO",pdir = CARPETA_DATA,file_format="pdb",overwrite=True)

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
        coordenadas_ca.append(residuo["CA"].get_coord()) # Extraxion del vector de posición en Angstroms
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

 ## Bloque 4: Automatización de PyMOL (Visualización estructural)

 # 1. Definir la ruta del script .pml dentro de la misma carpeta del proyecto
nombre_pml = os.path.join(CARPETA_PYMOL,"Modulo_1_render_1MBO.pml")

  # 2. Escritura de los comandos de PyMOL en el archivo "render_1MBO"
archivo_pdb_pymol = archivo_pdb.replace("\\","/")
with open (nombre_pml,"w") as f: # Crea el archivo de texto .pml
 f.write(f'load "{archivo_pdb_pymol}",mioglobina\n')
 f.write("hide everything\n")
 f.write("remove resn HOH\n")
 f.write("show cartoon,mioglobina\n")
 f.write("color slate,mioglobina\n")

 # Resaltar el grupo Hemo (HEM) y la histidina proximal (His 93)
 f.write("select grupo_hemo,resn HEM\n")
 f.write("show sticks, grupo_hemo\n")
 f.write("color firebrick, grupo_hemo\n")
 f.write("select his_proximal, resi 93 and name CB+CG+ND1+CD2+CE1+NE2\n")
 f.write("show sticks, his_proximal\n")
 f.write("color yellow, his_proximal\n")
 f.write("zoom grupo_hemo,10\n")
 # 3. Lanzar PyMOL ejecutando el script recién creado
subprocess.Popen([r"C:\Users\germa\AppData\Local\Schrodinger\PyMOL2\PyMOLWin.exe", nombre_pml])

