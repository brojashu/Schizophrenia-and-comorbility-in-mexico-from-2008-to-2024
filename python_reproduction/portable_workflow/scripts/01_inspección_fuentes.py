from f20_config import ROOT as F20_ROOT, OUTPUT as F20_OUTPUT, SCRIPTS as F20_SCRIPTS
import csv
from pathlib import Path
from itertools import islice

root = F20_ROOT

archivos = [
    root / "base_egresos2008_2024.csv",
    root / "Base_Saeh_afecciones_2008_2024" / "afecciones_2008_2024.csv"
]

for archivo in archivos:

    print("\n" + "=" * 60)
    print("ARCHIVO:", archivo.name)
    print("=" * 60)

    with archivo.open("rb") as f:
        muestra = b"".join(islice(f, 20))

    for encoding in ["utf-8-sig", "cp1252", "latin-1"]:
        try:
            texto = muestra.decode(encoding)
            break
        except UnicodeDecodeError:
            continue

    dialecto = csv.Sniffer().sniff(
        texto, delimiters=",;\t|"
    )

    lector = csv.reader(
        texto.splitlines(), dialect=dialecto
    )

    columnas = next(lector)

    print("Codificacion detectada:", encoding)
    print("Delimitador:", repr(dialecto.delimiter))
    print("Numero de variables:", len(columnas))

    print("\nVARIABLES:")

    for i, columna in enumerate(columnas, start=1):
        print(f"{i:03d}. {columna}")
