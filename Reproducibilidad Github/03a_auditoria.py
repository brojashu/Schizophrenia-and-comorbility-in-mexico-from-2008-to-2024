import csv
import re
from pathlib import Path
from itertools import islice

root = Path.home() / "Documents" / "INSP bases de datos"
archivo = root / "base_egresos2008_2024.csv"

objetivo = 5_000_843
patron = re.compile(r"[\udc80-\udcff]")

with archivo.open(
    "r",
    encoding="utf-8-sig",
    errors="surrogateescape",
    newline=""
) as f:

    lector = csv.reader(f)
    encabezado = next(lector)

    fila = next(islice(lector, objetivo - 1, objetivo))

    print("REGISTRO:", objetivo)
    print("Columnas esperadas:", len(encabezado))
    print("Columnas encontradas:", len(fila))

    for variable in ["id_insp", "anio_base", "afecprin"]:

        valor = fila[encabezado.index(variable)]
        errores = patron.findall(valor)

        print("\nVariable:", variable)
        print("Valor original:", repr(valor))
        print("Bytes incompatibles:", len(errores))

        for caracter in errores:

            print("Byte hexadecimal:", hex(ord(caracter) - 0xDC00))
