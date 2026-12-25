# Lost Light · Fase 1

Consulta [INFORME.md](INFORME.md) para los resultados y el alcance científico.

## Reproducción local

Desde la raíz de Lost Light, con Python 3.14, `curl` y unos 5 GB libres. SEP puede requerir un compilador C si no hay una rueda disponible. Las descargas se guardan en `phase1/data/` y reutilizan los archivos completos existentes. Los FITS parciales se pueden reanudar. Los datos, resultados y dependencias están excluidos de Git.

```bash
python3.14 -m venv phase1/.venv
phase1/.venv/bin/python -m pip install -r phase1/requirements.txt
phase1/.venv/bin/python phase1/fetch.py metadata
phase1/.venv/bin/python phase1/fetch.py images
phase1/.venv/bin/python phase1/fetch.py applause
phase1/.venv/bin/python phase1/fetch.py references
phase1/.venv/bin/python phase1/analyze.py
```

`analyze.py --geometry-only` requiere solo los metadatos de `fetch.py metadata`. La ejecución completa lee los FITS por memoria mapeada y conserva los parámetros de cada consulta junto a su respuesta. Para reproducir las cifras del informe, reutiliza los insumos identificados por SHA-256 en `results/input-sha256.json` y `results/verification.json`. El pipeline lee los snapshots originales en `applause-dr4-feasibility/`.

## Salidas

| Ruta dentro de `results/` | Contenido |
| --- | --- |
| `verification.json` | Longitud, SHA-256, CHECKSUM/DATASUM, comparación del WCS con la cabecera, punto medio y diagnóstico por recorte. |
| `overlap.json`, `sampled-area.json` | Solapamiento geométrico de cada par y huella común de los recortes antes de las máscaras por píxel. |
| `matches.csv`, `match-summary.csv`, `tile-summary.csv` | Asociaciones individuales y resúmenes por escaneo, recorte, método y referencia. Residuos en segundos de arco, observación menos referencia. |
| `pair-matches.csv`, `pair-summary.csv`, `pair-tile-summary.csv` | Correspondencias directas entre detecciones SEP de la primera y la segunda placa de cada par. |
| `cutouts/*.fits` | Recortes lineales de 1024 × 1024 píxeles y extensión `MASK`, con WCS TPV nominal y origen en el escaneo. La corrección tabulada previa al WCS se usa al medir posiciones SEP y al generar los paneles. `MASK=1` excluye el píxel. |
| `*-recortes.jpg` | Panel por pareja, con la primera placa a la izquierda de cada campo, norte arriba y este a la izquierda. El escalado de contraste es por recorte. El rojo marca píxeles excluidos. |
| `input-sha256.json` | Huellas de catálogos, metadatos, snapshots XML y configuración de máscaras. |

Los campos `r1c1` a `r3c3` recorren el cielo de sur a norte y de oeste a este. La máscara incorpora un margen de 256 píxeles, valores inválidos, un umbral conservador para valores próximos al límite de 16 bits y un rectángulo sobre un defecto lineal visible en 12163, documentado en `masks.json`. Para agregar uno, usa la clave del escaneo y una lista de rectángulos `[x0, y0, x1, y1]`, con origen 0, límites superiores exclusivos y coordenadas del FITS completo. El margen de extracción adicional de 16 píxeles se aplica dentro de cada recorte. La huella de la máscara fija se usa en el área WCS. Las máscaras por píxel están disponibles en cada recorte.

`image_sep` corresponde al centroide sobre los píxeles originales proyectado directamente por TPV. `image_sep_scanner_corrected` aplica antes la corrección de APPLAUSE, interpolada entre nodos publicados de `scanner-pattern.xml` por el eje establecido según `processes.xml`. En ambos métodos, las columnas `x` e `y` de SEP identifican el centroide original en el FITS. Para `applause_calib` y `applause_pixels_wcs`, esas columnas contienen las coordenadas de APPLAUSE en base 0, ya corregidas por PyPlate donde corresponde.
