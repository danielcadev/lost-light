# Lost Light · Piloto de nueve recortes

> Documento histórico del análisis parcial. El [informe de campo completo](INFORME.md) actualiza los resultados y las limitaciones.

24 de diciembre de 2026

## Archivos y geometría

Se descargaron los cuatro FITS de APPLAUSE DR4. Cada uno contiene 22.816 × 22.817 píxeles y ocupa 1.041.200.640 bytes. El análisis verifica CHECKSUM y DATASUM de los datos contra los encabezados y el registro de APPLAUSE y calcula SHA-256. Se comparó el WCS del FITS con la solución TPV elegida de APPLAUSE en una malla de 5 × 5 puntos. Se conservaron los snapshots de factibilidad, comprobados byte a byte contra el ZIP original. [Documentación de APPLAUSE DR4](https://www.plate-archive.org/cms/documentation/dr4/)

| Placas | Escaneo / solución, en orden | Área común WCS | Fracción de cada placa | Área común con borde y máscara |
| --- | --- | ---: | ---: | ---: |
| 9307 y 9311 | 12163 / 40301 y 12169 / 40305 | 33,193 deg² | 99,597 % y 99,627 % | 31,718 deg² |
| 9285 y 9286 | 12176 / 40311 y 12178 / 40321 | 33,277 deg² | 99,887 % y 99,777 % | 31,801 deg² |

Se proyectaron los cuatro bordes de cada FITS, con 513 muestras por borde, mediante el WCS que corresponde a cada solución. La intersección se calculó en una proyección local de área equivalente. El área recortada excluye 256 píxeles de cada lado y el rectángulo registrado para un artefacto de la placa 9307. El cálculo describe la cobertura geométrica y el margen fijo. La fracción utilizable para detectar fuentes depende también de defectos locales, saturación, fondo y sensibilidad.

## Método de contraste

- Se usó la fecha del punto medio `DATE-AVG` de cada FITS, comprobada contra `JD-AVG`. Los cuatro escaneos se examinaron en nueve posiciones comunes del cielo, con recortes nativos de 1024 × 1024 píxeles repartidos en una malla de 3 × 3 dentro del solapamiento. Los recortes conservan el WCS y su máscara por píxel.
- SEP estimó el fondo en bloques de 64 píxeles y extrajo fuentes a 5σ con un mínimo de cinco píxeles. Se aplicaron cortes de forma, banderas y distancia al borde del recorte. Se eligió la polaridad con el contraste de ambas extracciones contra el catálogo APPLAUSE del recorte central. También se compararon, para el mismo identificador APPLAUSE, el cielo publicado en `source_calib` y el resultado de aplicar el WCS a la posición en píxeles de `source`. [Tablas de APPLAUSE DR4](https://www.plate-archive.org/metadata/applause_dr4/)
- Los FITS llevan el WCS refinado con las coordenadas ya corregidas por el patrón del escáner. Para contrastar posiciones extraídas de píxeles originales, se interpoló linealmente el desplazamiento tabulado por APPLAUSE y se restó antes del WCS en el eje que indica PyPlate. Se excluyeron del interpolador los nodos marcados como extrapolados. Se conservó la medición anterior a la corrección. Los escaneos 12163, 12169 y 12176 se corrigieron en el eje Y del detector. El 12178 quedó en el intervalo en que PyPlate conserva ambos ejes. [Método de APPLAUSE, sección 4.4](https://arxiv.org/html/2404.17355v1), [implementación de PyPlate](https://github.com/astrotuvi/pyplate/blob/master/pyplate/process/sources.py)
- Gaia DR3 se propagó desde la época de cada fuente, J2016.0, al punto medio de cada exposición. Se aplicó movimiento propio lineal en el plano tangente, con `pmra` ya ponderado por coseno de declinación. Se exigió RUWE < 1,4 y error combinado de movimiento propio < 3 mas/año. El control de época conserva los mismos identificadores ajustados y calcula su residuo usando J2016.0. El modelo omite paralaje anual, perspectiva y movimiento no lineal. [Diccionario de datos de Gaia DR3](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html)
- Pan-STARRS1 DR2 aporta posiciones de otro conjunto de imágenes. Se usó el catálogo `mean` con al menos tres detecciones, magnitud r entre 9 y 20 y época media válida. Se identificó una contraparte Gaia única dentro de 2″ de J2016.0 y se exigió concordancia ≤ 0,6″ al llevar Gaia a la época PS1. Se propagó desde la posición observada por PS1 con el movimiento propio de Gaia, limitado a 100 mas/año. Se conservó además un control con coordenadas PS1 sin corrección para fuentes con movimiento propio < 5 mas/año. La astrometría distribuida de PS1 DR2 incorpora [correcciones con Gaia EDR3](https://archive.stsci.edu/contents/newsletters/july-2022/updated-astrometry-for-the-pan-starrs1-catalog). [API de MAST](https://catalogs.mast.stsci.edu/docs/panstarrs.html), [calibración de Pan-STARRS](https://doi.org/10.3847/1538-4365/abb82a)
- Los cruces históricos usan vecinos mutuos, un radio de 3″ y exclusión de segundos vecinos dentro de ese radio en ambos sentidos. Los percentiles se calculan sobre asociaciones aceptadas. Los residuos individuales y por recorte se guardan para inspección.

## Resultados en los recortes

Se descargaron 37.356 filas APPLAUSE para las soluciones elegidas, 120.163 filas de Gaia DR3 y 240.700 de Pan-STARRS1 DR2 en los nueve conos empleados. El WCS de cada cabecera y su solución de APPLAUSE coincidieron en los 25 puntos de prueba. Los 36 recortes cubren aproximadamente **0,603 deg² comunes por par**, alrededor del 1,9 % de la huella común tras recortar el borde. En 12163/r2c3 se enmascaró un defecto lineal visible. El rectángulo cubre el 1,15 % de ese recorte y aparece en rojo en el panel. Se verificaron el WCS local, la matriz de píxeles y la máscara de los 36 FITS derivados.

| Placa / escaneo | Punto medio (UT del FITS) | Filas APPLAUSE en los conos | SEP × Gaia DR3, N / P50 / P90 | SEP × PS1, N / P50 / P90 |
| --- | --- | ---: | ---: | ---: |
| 9307 / 12163 | 1956-10-31 18:43:54 | 9.293 | 2.058 / 0,73″ / 2,31″ | 1.996 / 0,72″ / 2,31″ |
| 9311 / 12169 | 1956-10-31 23:36:06 | 10.305 | 2.140 / 0,92″ / 2,30″ | 2.070 / 0,92″ / 2,29″ |
| 9285 / 12176 | 1956-11-09 18:37:55 | 7.953 | 2.029 / 0,58″ / 1,95″ | 1.979 / 0,57″ / 1,95″ |
| 9286 / 12178 | 1956-11-09 19:30:37 | 9.805 | 2.291 / 0,65″ / 1,58″ | 2.220 / 0,64″ / 1,51″ |

P50 y P90 son percentiles de separación radial entre asociaciones aceptadas. La tabla usa posiciones SEP corregidas por el escáner y las referencias a la época de la placa. Las fechas se toman de las horas UT registradas por el archivo. Su representación como escala UTC en Astropy se usa para calcular el año juliano, sin interpretar esa etiqueta como una realización histórica exacta de UTC.

La mejora más clara al aplicar el patrón estuvo en SEP frente al catálogo APPLAUSE. La mediana bajó de 1,31″ a 0,18″ en 12163, de 1,36″ a 0,18″ en 12169 y de 1,26″ a 0,17″ en 12176. En 12178 fue 0,16″. Para las fuentes de APPLAUSE unidas por el mismo identificador, el P90 entre la posición de catálogo y su reproyección desde las coordenadas APPLAUSE fue menor de 0,0006″ en los cuatro escaneos. Esa comprobación verifica la convención de píxeles y el WCS que usa el catálogo. Frente a Gaia, la corrección del escáner redujo las medianas desde 1,52″, 1,67″ y 1,38″ a 0,73″, 0,92″ y 0,58″, respectivamente.

La propagación de Gaia redujo entre 0,02″ y 0,10″ la mediana en los cuatro escaneos frente a los mismos identificadores en J2016.0. El control PS1 de bajo movimiento propio dio medianas entre 0,63″ y 0,92″. A escala local, la mediana corregida frente a Gaia llegó a 2,37″ en el recorte r1c3 de 12169. La mediana global oculta variación espacial. En 12176/r3c1, SEP obtuvo 232 asociaciones con Gaia y 229 con PS1, mientras que el catálogo APPLAUSE de la solución solicitada aportó dos fuentes que pasaron los filtros y ninguna asociación con esas referencias. Una consulta adicional al cono de 0,17° alrededor de ese recorte halló 395 entradas etiquetadas `solution_num=0` y nueve con `solution_num=1`. La comparación conserva la solución 40311, que corresponde a `solution_num=1`. La consulta y su respuesta se guardaron en `phase1/data/diagnostics/`.

| Par | Asociaciones directas SEP | P50 antes → después | P90 después |
| --- | ---: | ---: | ---: |
| 9307 y 9311 | 2.244 | 0,71″ → 0,67″ | 1,50″ |
| 9285 y 9286 | 2.168 | 1,08″ → 0,73″ | 1,71″ |

Los conteos de la tabla de pares corresponden a las asociaciones después de aplicar la corrección del escáner. El conjunto aceptado puede variar entre las dos mediciones.

## Alcance

La fase confirma la viabilidad técnica de acceder a los archivos, registrar los dos pares y comparar detecciones extraídas de sus imágenes. Gaia DR3 mide concordancia con una referencia emparentada con Gaia EDR3, usada por APPLAUSE para construir la solución. No se dispuso de una lista de estrellas excluidas del ajuste ni se hizo un ajuste con muestra reservada. Pan-STARRS aporta imágenes distintas y comparte parte del marco y del tratamiento de movimientos propios con Gaia. [Método astrométrico de APPLAUSE](https://arxiv.org/html/2404.17355v1), [calibración de Pan-STARRS](https://doi.org/10.3847/1538-4365/abb82a)

Las métricas están condicionadas por los nueve recortes, los filtros de calidad y el radio de asociación. Pueden intervenir mezclas de fuentes, coincidencias fortuitas, defectos sin enmascarar y diferencias de sensibilidad entre emulsión y catálogos modernos. El contraste corresponde a dos noches, ambas con filtro RG1 y emulsión Agfa H-Alpha. Una asociación ausente es un dato de cruce. Atribuirla a un transitorio exigiría comprobar sensibilidad local y completitud, medir flujo en la posición esperada y descartar defectos y fuentes confundidas.

El código y las instrucciones de reproducción están en `phase1/`. Los catálogos y sus consultas están en `phase1/data/`. Los cruces individuales, las huellas de integridad, los paneles y los recortes están en `phase1/results/`.
