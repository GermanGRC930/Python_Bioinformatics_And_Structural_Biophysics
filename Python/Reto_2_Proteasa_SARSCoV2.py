#yapf: disable
# Reto 2: Auditoria multi-cadena y bolsillo activo de la Proteasa Principal del SARSCoV-2

## Carga y filtrado de la Proteasa principal del SARSCoV-2 (6LU7)
#yapf: enable
import os  # Acceso módulo os-interfaz Python-interactuar SO
import numpy as np  # Numpy librería fundamental de cómputo científico en Python
import subprocess  # Librería estándar de Python permite ejecutar comandos del sistema y controlar procesos externos desde el script
import pandas as pd  # Librería para manipular y analizar datos tabulares
from Bio.PDB import PDBList, PDBParser  # Bio.PDB módulo de Biopython, PDBList: descarga archivos de estructuras desde el servidor del PDB, PDBParser: Leer y parsea un arvhivo
from Bio.SeqUtils import seq1  # Importa la función seq1 de Biopython convierte la secuencia proteíca de código de 3 letras a 1 letra (estándar IUPAC).
#yapf: disable
# 1.- Definir la carpeta del script para evitar guardar archivos en otros directorios
CARPETA_SCRIPT = os.path.dirname(os.path.abspath(__file__))  # Archivo .py
CARPETA_DATA = os.path.join(CARPETA_SCRIPT, "..", "Data", "ENT")  # Archivo .ent-- estructura de la molécula
CARPETA_PYMOL = os.path.join(CARPETA_SCRIPT, "..", "PyMOL")  # Archivo .pml-- para ejecutar la visualización en PyMOL
CARPETA_CSV = os.path.join(CARPETA_SCRIPT, "..", "Data", "CSV")
os.makedirs(CARPETA_CSV, exist_ok=True)


#yapf:enable
def analizar_proteasa_SARSCoV2(pdb_id="6LU7"):
    #yapf: disable
    # 2. Descargar el archivo estructural de la Proteasa principal del SARSCoV-2
    pdbl = PDBList()
    archivo_pdb = pdbl.retrieve_pdb_file('6LU7', pdir=CARPETA_DATA, file_format="pdb", overwrite=True)
