# Reto 1: Auditoria de la Ubiquitina (1UBQ) y sus extremos polipépticos

## Carga y filtrado de la Ubiquitina humana (1UBQ), acceso a la cadena "A" y extracción 
## de aminoácidos que tengan C_alfa

import os # Acceso módulo os-interfaz Python-interactuar SO
import numpy as np # Numpy librería fundamental de cómputo científico en Python
import subprocess # Librería estándar de Python permite ejecutar comandos del sistema y controlar procesos externos desde el script
from Bio.PDB import PDBList, PDBParser # Bio.PDB módulo de Biopython, PDBList: descarga archivos de estructuras desde el servidor del PDB, PDBParser: Leer y parsea un arvhivo
from Bio.SeqUtils import seq1 # Importa la función seq1 de Biopython convierte la secuencia proteíca de código de 3 letras a 1 letra (estándar IUPAC).

# 1.- Definir la carpeta del script para evitar guardar archivos en otros directorios
CARPETA_SCRIPT = os.path.dirname(os.path.abspath(__file__)) # Archivo .py 
CARPETA_DATA = os.path.join (CARPETA_SCRIPT,"..","Data","ENT") # Archivo .ent-- estructura de la molécula
CARPETA_PYMOL = os.path.join(CARPETA_SCRIPT,"..","PyMOL") # Archivo .pml-- para ejecutar la visualización en PyMOL

def analizar_ubiquitina (pdb_id = "1UBQ"):

    # 2. Descargar el archivo estructural de la Ubiquitina (1UBQ)
    pdbl = PDBList() # Descarga el archivo PDB dentro de Biopython para parsearlo y manipularlo
    archivo_pdb = pdbl.retrieve_pdb_file("1UBQ",pdir= CARPETA_DATA,file_format="pdb",overwrite=True)

    # 3. Parsear el archivo siguiendo la estructura SMCRA (Structure → Model → Chain → Residue → Atom)
    parser = PDBParser(QUIET=True)
    estructura = parser.get_structure("1UBQ",archivo_pdb)

    modelo = estructura[0]
    cadena = modelo["A"]

    ## Procesamiento, filtrado y extracción de coordenadas C_alfa
    
    # Listas para almacenar los datos limpios
    secuencia_1letra = ""
    coordenadas_ca = []
    numeros_residuo = []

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
    
    ## Cálculo vectorial de distancias y auditoria de continuidad

    # Convierte la lista de coordenadas en una matriz de Numpy (153 filas x 3 columnas)
    Matriz_ca = np.array(coordenadas_ca)
    # Calcular si existe alguna ruptura geométrica
    rupturas = []
    for i in range (len(Matriz_ca)-1):
        distancia = np.linalg.norm(Matriz_ca[i+1]-Matriz_ca[i]) # Cálculo de la norma de vector o matriz
        if distancia > 4.2 or distancia <3.4:
            rupturas.append ((numeros_residuo[i],numeros_residuo[i+1],round(float(distancia),2)))

    ## Automatización PyMOL (Visualización estructural)

    # Definición de la ruta del script .pml dentro de la misma carpeta del proyecto
    archivo_pml = os.path.join(CARPETA_PYMOL,f"Reto_1_Ubiquitina_{pdb_id}.pml")
    with open (archivo_pml,"w") as f: # Crea el archivo de texto .pml
        f.write(f"load {archivo_pdb}, Ubiquitina\n")
        f.write("hide everything\n")
        f.write("remove resn HOM\n")
        f.write("show cartoon,Ubiquitina\n")
        f.write("color slate, Ubiquitina\n")
        # Resaltar extremo N-Terminal del primer aminoácido de la cadena
        f.write("select n_terminal, resi 1\n")
        f.write("show spheres, n_terminal\n")
        f.write("color green, n_terminal\n")
        f.write("select c_terminal, resi 76\n")
        f.write("show spheres, c_terminal\n")
        f.write("color magenta, c_terminal\n")
        # Código para abrir PyMOL desde Python
    subprocess.Popen([r"C:\Users\germa\AppData\Local\Schrodinger\PyMOL2\PyMOLWin.exe", archivo_pml])
    return{
        "secuencia": secuencia_1letra,
        "total_residuos": len(secuencia_1letra),
        "rupturas": rupturas,
        "script_pml": archivo_pml
    }
# Bloque de ejecución directa en Python
if __name__ == "__main__":
    resultado = analizar_ubiquitina("1UBQ")
    print (f"Total residuos estándar: {resultado['total_residuos']}")
    print(f"Secuencia (1 letra): {resultado['secuencia']}")
    print(f"Rupturas detectadas (>4.2 A): {resultado['rupturas']}")
    print(f"Script generado para PyMOL: {resultado['script_pml']}")


    

    

        











