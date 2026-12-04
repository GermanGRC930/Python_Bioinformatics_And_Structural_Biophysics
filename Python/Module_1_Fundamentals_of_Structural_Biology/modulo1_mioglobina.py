# Modulo1_mioglobina.py
# Módulo 1: Parseo de 1MBO, auditoría de C-alfa y automatización .pml para PyMOL

import os
import subprocess # Necesario para abrir PyMOL
import numpy as np  # cálculo vectorial rápido
from Bio.PDB import PDBList, PDBParser
from Bio.SeqUtils import seq1

# Ruta absoluta de la carpeta donde está guardado este archivo .py
CARPETA_ACTUAL = os.path.dirname(os.path.abspath(__file__))
def analizar_mioglobina(pdb_id="1MBO"):

    # 1. Descargar el archivo .pdb desde RCSB (se guarda en la misma carpeta)
    pdbl = PDBList()  # PDBList = Descarga el archivo PDB dentro de Biopython para poder parsearlo y manipularlo
    archivo_pdb = pdbl.retrieve_pdb_file(pdb_id, pdir=CARPETA_ACTUAL, file_format="pdb", overwrite=True)

    # 2. Parsear la jerarquía: Estructura -> Modelo -> Cadena -> Residuo -> Átomo
    parser = PDBParser(QUIET=True)
    estructura = parser.get_structure(pdb_id, archivo_pdb)
    modelo = estructura[0]
    cadena = modelo["A"]

    secuencia_1letra = ""
    coordenadas_ca = []
    numeros_residuo = []

    # 3. Recorrer residuos filtrando aguas (HOH) y heteroátomos (HETATM)
    for residuo in cadena:
        hetero_flag = residuo.id[0]

        # ' ' Indica aminoácido estándar (ignora 'W' de agua y 'H_HEM' del hemo)
        if hetero_flag == " " and "CA" in residuo:
            nombre_3letras = residuo.get_resname()
            secuencia_1letra += seq1(nombre_3letras)

            # Extraer vector [X, Y, Z] del C-alfa
            coord = residuo["CA"].get_coord()
            coordenadas_ca.append(coord)
            numeros_residuo.append(residuo.id[1])

    # Convertir la lista de coordenadas a una matriz NumPy (N x 3)
    matriz_ca = np.array(coordenadas_ca)

    # 4. Auditoría de continuidad peptídica (distancia de Ca_i a Ca_i+1 ~3.8 A)
    rupturas = []
    for i in range(len(matriz_ca) - 1):
        distancia = np.linalg.norm(matriz_ca[i + 1] - matriz_ca[i])
        if distancia > 4.2 or distancia < 3.4:
            rupturas.append((numeros_residuo[i], numeros_residuo[i + 1], round(float(distancia), 2)))

    # 5. Generar script automatizado .pml para PyMOL
    nombre_pml = os.path.join(CARPETA_ACTUAL, f"render_{pdb_id}.pml")
    with open(nombre_pml, "w") as f:
        f.write(f"load {archivo_pdb}, mioglobina\n")
        f.write("hide everything\n")
        f.write("remove resn HOH\n")
        f.write("show cartoon, mioglobina\n")
        f.write("color slate, mioglobina\n")
        # Resaltar grupo Hemo y la Histidina proximal (His 93 en 1MBO)
        f.write("select grupo_hemo, resn HEM\n")
        f.write("show sticks, grupo_hemo\n")
        f.write("color firebrick, grupo_hemo\n")
        f.write("select his_proximal, resi 93 and name CB+CG+ND1+CD2+CE1+NE2\n")
        f.write("show sticks, his_proximal\n")
        f.write("color yellow, his_proximal\n")
        f.write("zoom grupo_hemo, 10\n")
        # Código para abrir PyMOL desde Python
    subprocess.Popen([r"C:\Users\germa\AppData\Local\Schrodinger\PyMOL2\PyMOLWin.exe", nombre_pml])
    return {
        "secuencia": secuencia_1letra,
        "total_residuos": len(secuencia_1letra),
        "rupturas": rupturas,
        "script_pml": nombre_pml
    }

# Bloque de ejecución directa en Python
if __name__ == "__main__":
    resultado = analizar_mioglobina("1MBO")
    print(f"Total residuos estándar: {resultado['total_residuos']}")
    print(f"Secuencia (1 letra): {resultado['secuencia']}")
    print(f"Rupturas detectadas (>4.2 A): {resultado['rupturas']}")
    print(f"Script generado para PyMOL: {resultado['script_pml']}")
                              

    
    
