# Lost Light · Cuatro placas de Hamburgo en 1956

**Informe científico de la fase 1 · APPLAUSE DR4 · 24 de diciembre de 2026**  
Análisis exploratorio local. Sin registro previo de los cortes, publicación ni envío a una revista.

[Visor de las 935 señales](results/validation/visor.html) · [Tabla de los 319 casos sin asociación](results/validation/decisions.csv) · [Cuatro fichas prioritarias](results/validation/focus.csv) · [Borrador RNAAS](RNAAS.md) · [Reproducción](README.md)

## Resultado principal

**Ninguna de las señales permite confirmar un transitorio astronómico.** Cuatro detecciones tienen un perfil especialmente parecido al de las estrellas recurrentes, se reproducen al digitalizar el mismo vidrio en otra dirección, quedan aisladas en las otras tres exposiciones y carecen de una asociación moderna a 4″ dentro de la consulta. Dos de esas cuatro cambian de flujo entre digitalizaciones más de lo habitual en sus controles. Las dos de flujo más estable son **LL9285-112485** y **LL9286-159223**. Ambas siguen admitiendo un defecto fijo de emulsión.

La prueba de coma tiene un límite medido. En la periferia, solo el **49,6–54,8 %** de las estrellas de validación comparte el signo radial aprendido en otras estrellas de la misma zona. En ninguna de las cuatro placas se alcanza el 60 % exigido para interpretar el signo de una imagen individual. La conclusión para los 319 casos examinados es **prueba de coma no concluyente**. Por separado, la comparación de la forma local señala 76 perfiles atípicos y 243 compatibles al umbral exploratorio del 5 %.

La segunda digitalización aporta información importante. De esos 243 perfiles compatibles, **91 desaparecen** al volver a leer el mismo vidrio con profundidad suficiente. El parecido estelar por sí solo dejaría pasar señales que ni siquiera se reproducen en el escáner.

## 1. Qué se observó

El inventario de factibilidad del 2 de diciembre contenía 83 placas iniciales y 13 pares elegibles. Se tomaron dos noches distintas con el mismo filtro y emulsión en cada exposición. Las cuatro placas pertenecen a la colección Schmidt de Hamburgo, archivo 102. El filtro registrado es RG1(=610) y la emulsión Agfa H-Alpha. Las denominaciones instrumentales no implican una curva de transmisión medida ni una calibración absoluta.

| Placa | Punto medio UT en 1956 | Exposición | Escaneo principal / solución | Segunda lectura / solución | Detecciones SEP principales |
|---|---|---:|---|---|---:|
| 9307 | 31 oct 18:43:54 | 3.600 s | 12163 / 40301 | 12164 / 40302 | 212.186 |
| 9311 | 31 oct 23:36:06 | 3.600 s | 12169 / 40305 | 12170 / 40309 | 225.711 |
| 9285 | 9 nov 18:37:55 | 1.800 s | 12176 / 40311 | 12175 / 40308 | 209.515 |
| 9286 | 9 nov 19:30:37 | 1.800 s | 12178 / 40321 | 12177 / 40315 | 232.160 |

Las separaciones entre puntos medios son 4 h 52 min 12 s y 52 min 42 s. Cada lectura perpendicular comparte la exposición, el vidrio y la emulsión de su original. Se cuenta como control instrumental. La duración de un hipotético evento queda indeterminada. Los intervalos sin observar, la integración y la respuesta fotográfica impiden deducir una duración a partir de una sola placa.

Cada FITS tiene 22.816 × 22.817 píxeles, unos 0,91″ por píxel y 1.041.200.640 bytes. Se comprobaron tamaños, fechas, CHECKSUM, DATASUM, SHA-256 y correspondencia entre la cabecera y el WCS TPV publicado en 25 posiciones por imagen. La discrepancia máxima registrada fue 0″ a la precisión del cálculo. La igualdad de las dos representaciones del WCS es un control de integridad. Los errores en el cielo se miden aparte. Se preservaron los ocho archivos del snapshot y se verificaron contra el ZIP original. Véanse [verificación inicial](results/verification.json), [auditoría final](results/validation/checks.json) y [documentación de APPLAUSE](https://www.plate-archive.org/cms/documentation/dr4/).

### Antecedentes que motivan las pruebas

[Busko 2026a, arXiv:2603.20407v3](https://arxiv.org/abs/2603.20407v3), presentado en marzo y revisado en junio, estudia placas del Großer Schmidtspiegel de Hamburgo. Da importancia a la repetición en digitalizaciones perpendiculares, al perfil radial y a la anchura frente a imágenes vecinas de pico parecido. Aquí se añaden controles cuantitativos de fondo, respuesta entre lecturas y selección bilateral. Los radios de asociación, el extractor y los cortes son propios de este análisis.

[Busko 2026b, arXiv:2606.08319v4](https://arxiv.org/abs/2606.08319v4), presentado en junio y revisado en octubre, apareció el 12 de octubre en [The Open Journal of Astrophysics, 9](https://doi.org/10.33232/001c.172381). El trabajo emplea el Doppel-Reflektor de 0,6 m, que presenta coma marcada fuera del eje. El diseño Schmidt de estas cuatro placas permite esperar una señal distinta. Adaptamos la idea visual de comparar aberraciones con estrellas vecinas mediante momentos medidos y validación por sectores. La capacidad de distinguir luz de defectos se evalúa con estos datos. No atribuimos a Busko los umbrales ni la clasificación que siguen.

## 2. Cuánto cielo se comparó

Se muestrearon los bordes con 513 puntos por lado y se intersectaron los polígonos en una proyección azimutal equivalente de Lambert centrada en AR 7,78°, Dec +62,41°. Con 129 y 2.049 puntos por lado la variación del solapamiento fue inferior a 0,00001 deg². Los dos primeros niveles son puramente geométricos. El tercero amplía el margen de 256 a 275 píxeles para fotometría y recorta el soporte del escáner.

| Par | Área común WCS (deg²) | Fracción de cada placa | Con borde y máscara (deg²) | Margen de 275 px antes de la tabla (deg²) | Con tabla válida (deg²) |
|---|---:|---|---:|---:|---:|
| 9307 / 9311 | 33,19293 | 99,60 % / 99,63 % | 31,71822 | 31,60951 | 30,62732 |
| 9285 / 9286 | 33,27730 | 99,89 % / 99,78 % | 31,80122 | 31,69300 | 30,77405 |

Las dos huellas con soporte suman 61,40136 deg² de comparaciones por par. Su **unión cubre 31,68426 deg² de cielo distinto** y la intersección de las cuatro exposiciones ocupa 29,71710 deg². La búsqueda es bidireccional y el mismo cielo puede aparecer varias veces. La suma de direcciones no sirve como denominador para una tasa.

La disponibilidad de suficientes estrellas para el registro y la transferencia fotométrica reduce más la superficie. Una malla equivalente de 512 × 512 sobre 6° × 6° da las siguientes estimaciones antes de aplicar cortes de señal y de vecinos. La mayor diferencia de la columna final respecto a 256 × 256 es 0,0171 deg². Es una prueba de convergencia numérica.

| Origen → compañera | Con registro local (deg²) | Con calibración y aperturas válidas (deg²) |
|---|---:|---:|
| 9307 → 9311 | 29,115 | 24,316 |
| 9311 → 9307 | 29,115 | 24,305 |
| 9285 → 9286 | 29,100 | 22,025 |
| 9286 → 9285 | 29,098 | 22,110 |

[Desglose de superficies](results/validation/areas.csv) · [Unión e intersección](results/validation/footprint.json)

### Límite de la corrección del escáner

Se sigue el criterio de PyPlate descrito por [APPLAUSE, §4.4](https://arxiv.org/html/2404.17355v1) y su [implementación de coordenadas](https://github.com/astrotuvi/pyplate/blob/master/pyplate/process/sources.py). Con el eje seleccionado por el cociente del patrón se resta el desplazamiento interpolado linealmente de la coordenada cruda. Se excluyen los nodos marcados como extrapolados. El inverso se evalúa sobre la tabla monótona de coordenadas corregidas. Los centros fuera de ella no se clasifican como ausencias.

En coordenadas de origen cero, los intervalos válidos de Y son 599–22.099 en 12163, 399–22.099 en 12169 y 549–22.149 en 12176. Para 12178 el cociente queda en el intervalo de inacción de PyPlate. Ese escaneo participa en el recorte común por su compañera 12176. El único rectángulo fijo adicional en 12163 está en [masks.json](masks.json).

Medimos el efecto contra la misma máscara y margen, sin imponer los extremos tabulados, con una malla de 768 × 768. La pérdida geométrica global es 0,9822 deg² (3,11 %) y 0,9189 deg² (2,90 %). **Se concentra en la periferia.** Las dos primeras zonas, de 0 a 2°, no pierden área en esta malla. Entre 2 y 2,75° la pérdida común es del 0,11–0,45 %.

| Radio ≥2,75° referido a la placa | Superficie de base (deg²) | Pérdida por su propia tabla | Pérdida por ambas | Superficie conservada (deg²) |
|---|---:|---:|---:|---:|
| 9307 | 7,890 | 12,03 % | 12,03 % | 6,941 |
| 9311 | 7,890 | 8,48 % | 11,81 % | 6,958 |
| 9285 | 7,969 | 11,33 % | 11,33 % | 7,066 |
| 9286 | 7,972 | 0,00 % | 11,38 % | 7,065 |

La zona radial se define por placa, de modo que las áreas por anillo difieren levemente dentro de cada par. De los 319 casos sin asociación, 71 están en el anillo exterior. El centro más cercano a un extremo tabulado queda a 49,1 px, suficiente para medir los momentos con radio de 9 px. Solo LL9285-205567 y LL9285-205568 quedan a menos de 100 px. Ambas segundas lecturas exceden el radio permitido de calibración fotométrica. Ninguno de los 140 casos repetidos y aislados está a menos de 250 px de esos extremos en las lecturas principales.

Conservando vecinos, centro y eje, se repitieron los rangos de forma con desplazamientos de píxel sin corregir. Cambian 4 de 319 clasificaciones, 2 de las 140 y ninguna de las cuatro más típicas. El cambio absoluto mediano de la asimetría radial es 0,00003 y el máximo 0,0374. Esta comparación prueba la transformación local de los momentos. No reconstruye la zona excluida ni elimina todos los posibles efectos del escáner. [Cobertura por anillo](results/validation/scanner-coverage.csv) · [Contrastes de robustez](results/validation/contrast.json)

## 3. Registro y residuos astrométricos

Se extrajeron las fuentes en 225 núcleos disjuntos por escaneo, de hasta 1.536 px y con 48 px adicionales para el fondo. Se invirtió la polaridad de los negativos. La máscara incluye píxeles inválidos, valores ≤0 o ≥65.520, borde y defectos fijos, con dilatación de 5 × 5. SEP usó fondo de 64 × 64, umbral de 4,5 veces el ruido local, al menos cinco píxeles y desmezcla a 32 niveles con contraste 0,005. Se retuvieron 879.572 entradas finitas en los principales. Se excluyeron 254 registros numéricamente inválidos. La extracción cubre los núcleos completos dentro del borde.

Sobre estrellas de calidad, se exigió vecindad mutua a menos de 4″ y segundo vecino a más de 6″ en ambos catálogos. Se dividieron las coincidencias al azar con semilla fija en mitades de ajuste y prueba. Para cada posición se restó el vector mediano de las 40 anclas de ajuste más próximas. El centro satisface máx(|este|, |norte|) <1° y el borde supera 2,35°. Estas regiones rectangulares son distintas de los anillos usados para óptica. Las separaciones internas se aproximan en coordenadas angulares locales.

| Par | Región | N de prueba | P50 antes → después (″) | P95 antes → después (″) |
|---|---|---:|---:|---:|
| 9307 / 9311 | Toda | 54.417 | 0,947 → 0,493 | 2,535 → 1,603 |
| | Centro | 8.819 | 0,890 → 0,466 | 2,180 → 1,481 |
| | Borde | 11.916 | 1,008 → 0,538 | 2,889 → 1,751 |
| 9285 / 9286 | Toda | 53.820 | 0,854 → 0,481 | 2,365 → 1,472 |
| | Centro | 8.810 | 0,749 → 0,452 | 1,777 → 1,376 |
| | Borde | 11.979 | 1,157 → 0,526 | 3,009 → 1,549 |

Los P95 máximos en 64 celdas son 2,42″ y 1,78″. El emparejamiento inicial trunca las colas de error. La partición reserva estrellas para probar el ajuste local entre placas y sigue condicionada a coincidencias identificables.

![Curvas de separación y mapas de error relativo por celda](results/validation/figures/registro.png)

[Par de octubre](results/validation/pair-9307-9311.json) · [Par de noviembre](results/validation/pair-9285-9286.json) · [Registro entre noches](results/validation/registration-nights.json)

## 4. Búsqueda bilateral y sensibilidad

En cada dirección se proyectaron las detecciones cubiertas a la otra placa, con corrección local calculada en la dirección correspondiente. Cualquier entrada SEP proyectable de la compañera a ≤4″ vetó la unilateralidad, incluidas las de calidad insuficiente para registrar. Quedaron 217.066 entradas sin vecino de 860.188 entradas sobre el área común. Son recuentos direccionales.

| Origen | Área común, N | Sin vecino | Morfología y píxeles | Detección positiva | Profundidad suficiente | Tras fotometría y controles | P95 | P95 y entorno | P50 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 9307 | 206.896 | 29.496 | 4.704 | 1.227 | 529 | 287 | 93 | 92 | 0 |
| 9311 | 220.741 | 43.371 | 13.922 | 2.835 | 406 | 133 | 35 | 35 | 1 |
| 9285 | 205.066 | 60.932 | 4.029 | 1.012 | 273 | 237 | 124 | 123 | 5 |
| 9286 | 227.485 | 83.267 | 16.503 | 2.042 | 379 | 278 | 170 | 168 | 3 |
| **Total** | **860.188** | **217.066** | **39.158** | **7.116** | **1.587** | **935** | **422** | **418** | **9** |

**Fotometría forzada.** Un estimador lineal ajusta una gaussiana normalizada dentro de 6 px. El ancho se toma de 60 estrellas cercanas mediante la mediana de √(ab), con a y b de SEP. El fondo y su dispersión robusta proceden de la mediana y de 1,4826 veces la desviación absoluta mediana (MAD) en un anillo de 8–12 px. La amplitud es Σ[(imagen − fondo) K] / ΣK², con K el núcleo gaussiano. Cada exposición tiene su propio factor de ruido obtenido en posiciones a más de 9 px de entradas SEP. La prueba usa posiciones distintas de las empleadas para estimarlo. La señal/ruido (S/R) es instrumental y su cola empírica importa más que una interpretación gaussiana.

| Placa | Factor sobre el error nominal | Veto en posiciones de cielo de prueba | Estrellas recurrentes con profundidad suficiente | Falsas ausencias en ese control |
|---|---:|---:|---:|---:|
| 9307 | 4,713 | 226 / 5.376 (4,20 %) | 4.758 | 0 |
| 9311 | 4,587 | 257 / 5.410 (4,75 %) | 4.578 | 0 |
| 9285 | 4,261 | 127 / 5.408 (2,35 %) | 4.122 | 0 |
| 9286 | 4,149 | 115 / 5.524 (2,08 %) | 3.970 | 0 |

El veto en cielo mide la frecuencia de máximos ≥3,5 entre nueve posiciones locales, incluidos objetos débiles no catalogados. Para las 17.428 pruebas de recurrencia se exigió de antemano una coincidencia entre placas. Su resultado está condicionado por esa selección y puede contar la misma estrella en ambas direcciones. No permite estimar la tasa global de falsas alarmas.

**Transferencia de flujo.** Por dirección se usaron entre 23.985 y 23.999 calibradores. Para cada objeto se seleccionaron 40 de flujo más parecido entre los 120 más próximos. El percentil 10 del cociente de respuestas proporciona una predicción conservadora del flujo en la compañera. Del 8,0 al 11,9 % de los controles separados cayó por debajo de ese percentil según dirección. La respuesta de la emulsión y el color pueden variar.

**Cortes iniciales.** Se exigió extracción sin banderas, perfil con ejes y anchura compatibles con el vecindario, elongación ≤1,65, siguiente fuente propia a más de 8″, píxeles limpios, S/R central ≥10 y residuo de ajuste <2,8. Este último incorpora un término del 15 % del modelo. La S/R esperada al percentil 10 debía ser ≥10 en la compañera y la medida máxima <3,5 en la cuadrícula de desplazamientos −2, 0 y +2 px en ambos ejes. El registro requiere radio <500″ para 40 anclas y P95 de celda <3″. La transferencia requiere radio <900″ para 120 anclas. Se aceptan a lo sumo tres detecciones unilaterales, incluida la propia, en 25 px y ninguna fuente del 1 % más brillante a ≤22 px, excluyendo el propio objeto.

Para los 319 casos sin asociación moderna, el umbral 3,5 veces el error de la compañera dividido por el flujo esperado a ganancia mediana tiene P10, mediana y P90 de 0,131, 0,214 y 0,283. Son umbrales relativos de detección. La no detección no fija un límite superior con cobertura estadística conocida ni una magnitud física.

### Forma puntual y defectos

Se centraron las imágenes por interpolación bilineal, se restó el cielo y se normalizó el flujo a 6 px. Para cada perfil se compararon 48 estrellas recurrentes próximas en posición y logaritmo de flujo. El estadístico es la mayor desviación robusta de siete rasgos. Anchura, dos componentes de elipticidad y concentración se evalúan a dos colas. Asimetría al girar 180°, rugosidad y discrepancia frente a la plantilla mediana se penalizan por exceso. Las distribuciones de control se calibraron en cinco intervalos de S/R con divisiones en 14, 20, 30 y 45. La biblioteca, la calibración del corte y su prueba usan muestras disjuntas.

El corte P95 retiene 31.788 de 33.458 controles de prueba (95,0 %). De las 935 señales, pasan 781 al P99, 422 al P95, 176 al P90 y 9 al P50. **P50 es una selección estricta de semejanza**, sin interpretación probabilística sobre el origen. Un segundo control busca trazos claros u oscuros a 60 ángulos en brazos opuestos de 14–47 px y exceso de detecciones sin vecino en un radio de 100 px. Con los dos límites P99,5, se marcaron 274 de 33.458 controles (0,82 %) y 9 de 935 señales, cuatro de ellas entre las 422. Los defectos curvos, granos de emulsión y mezclas puntuales pueden escapar a estos criterios.

[Cuatro ejemplos rechazados por la forma](results/validation/figures/descartes.png) · [Registro completo con flujos, errores, cortes y vecinos](results/validation/audit.csv)

### Inyección y recuperación

Se inyectaron plantillas empíricas estelares en copias en memoria de teselas nativas, con una biblioteca ajena a la de clasificación y a los controles de corte. Se distribuyeron 128 teselas por placa en 8 × 8 estratos. Cada tesela contiene 81 posiciones perturbadas al azar, sin exigir cielo vacío. Hubo **40.920 ensayos** dentro del soporte común, incluidos 4.554 a flujo cero. El nivel k multiplica la mediana del error corregido en cielo vacío de la placa de origen. No equivale a una S/R local exacta.

Se repitieron SEP y la selección hasta el perfil y el entorno. Una recuperación nueva requiere centroide a ≤3 px de la inyección y ninguna detección anterior a ≤4″ de su posición. Para los vecinos y el entorno se conservó el catálogo original y se aproximó el efecto de la fuente insertada. Las tasas se refieren a toda la muestra inyectada dentro del soporte, incluyendo zonas sin suficientes anclas. No deben multiplicarse directamente por el área ya reducida por calibración.

| Nivel k | N | Nueva SEP | P95 y entorno | P50 y entorno |
|---:|---:|---:|---:|---:|
| 0 | 4.554 | 5 | 0 | 0 |
| 10 | 4.552 | 3.864 | 418 (9,2 %) | 264 (5,8 %) |
| 15 | 4.541 | 4.145 | 1.783 (39,3 %) | 1.121 (24,7 %) |
| 20 | 4.548 | 4.218 | 1.999 (44,0 %) | 1.281 (28,2 %) |
| 30 | 4.551 | 4.265 | 2.043 (44,9 %) | 1.127 (24,8 %) |
| 45 | 4.554 | 4.315 | 1.963 (43,1 %) | 935 (20,5 %) |

Para k = 20 las tasas P95 con entorno por placa son 43,9 % [39,7–47,9], 42,6 % [37,9–47,2], 43,5 % [38,0–49,0] y 45,7 % [40,6–51,0]. Los intervalos del 95 % usan 2.000 remuestreos de teselas. El descenso de P50 a niveles altos aconseja cautela con la transferencia de las plantillas simuladas. Las inyecciones añaden cuentas digitales y no simulan la física de exposición y revelado, una PSF de destello breve, ni todas las no linealidades de la placa.

En otra prueba, se colocó en la compañera el flujo predicho al P10 de cada una de las 935 señales, con 12 perturbaciones de posición extraídas de residuos locales reservados. Las **11.220 de 11.220** superaron el umbral forzado de 3,5. Se repite el mismo fondo y se supone una fuente de aspecto estelar con la transferencia estimada. Esta prueba responde a si una contraparte así modelada habría dejado señal medible. No da la completitud de extremo a extremo y no descarta defectos del original.

![Recuperación frente al flujo insertado, con intervalos del 95 % por teselas](results/validation/figures/sensibilidad.png)

[Resultados de todos los niveles, incluidos 5, 8 y 12](results/validation/recovery.csv)

## 5. Gaia DR3 y Pan-STARRS1 DR2

Se consultó el campo completo con una malla fija de 8 × 8 conos por catálogo, paso 0,76° y radio 0,5472°. El centro se definió por el campo histórico. Los identificadores y las posiciones candidatas se cruzaron localmente. Se comprobaron el estado de respuesta, posibles truncamientos, límites de los conos, identificadores enteros de 64 bits y duplicados por solapamiento. Las 120.163 entradas Gaia y las 102.861 PS1 del piloto que cumplen los cortes de comparación se recuperaron en la malla. La cobertura de la consulta no garantiza la completitud del catálogo.

- **Gaia DR3** aporta 2.385.901 identificadores únicos con G ≤20,5. Se propagaron los 2.365.361 con movimiento propio disponible desde J2016.0 al punto medio de cada exposición. Se usó un desplazamiento angular lineal con μᵅ* ya ponderado por cos δ. Los 20.540 restantes se conservaron en su posición publicada como alertas. El conjunto astrométrico de calidad exige RUWE <1,4 y error combinado de movimiento propio <3 mas/año. A casi 59,2 años este límite corresponde a unos 0,18″ solo por movimiento propio. Se omitieron paralaje anual, aceleración, perspectiva y covarianzas completas. [Modelo de datos Gaia DR3](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html)
- **Pan-STARRS1 DR2** aporta 2.136.781 objetos de la tabla *mean*, con al menos tres detecciones y 0 < r medio PSF ≤20,5. Para 1.890.441 se pudo asociar una única Gaia de calidad en 2″, exigir movimiento ≤100 mas/año y concordancia ≤0,6″ a la época media PS1. Se desplazó la posición PS1 con ese movimiento. Los demás se conservaron sin propagación y quedan etiquetados. [API de MAST](https://catalogs.mast.stsci.edu/docs/panstarrs.html)

**Dependencia de las referencias.** El WCS de [APPLAUSE DR4](https://arxiv.org/html/2404.17355v1) deriva de Gaia EDR3. [Gaia DR3](https://gea.esac.esa.int/archive/documentation/GDR3/) conserva su solución astrométrica. PS1 aporta imágenes distintas, pero la astrometría *mean* distribuida se corrigió con Gaia EDR3 y además utilizamos movimientos de Gaia. Véanse [la actualización de MAST](https://archive.stsci.edu/contents/newsletters/july-2022/updated-astrometry-for-the-pan-starrs1-catalog) y [White et al. 2022](https://doi.org/10.3847/1538-3881/ac7ab6). Esto actualiza la mención a DR1 del piloto. Las estrellas reservadas validan nuestro ajuste adicional. Se desconoce qué objetos participaron en el WCS original. **No hay una validación absoluta independiente**.

Para la comparación astrométrica se usaron estrellas recurrentes, magnitudes 9–16,5 en cada catálogo, identificación mutua a ≤6″ y segundos vecinos a >8″. Un ajuste local de 40 estrellas Gaia de entrenamiento se probó con estrellas reservadas. Los valores de la tabla son medianas angulares en segundos de arco. «Antes» incluye la corrección tabulada del escáner y la propagación.

| Placa | N Gaia / PS1 de prueba | Gaia antes → local | Gaia centro / borde local | PS1 antes → local | PS1 centro / borde local |
|---|---:|---:|---:|---:|---:|
| 9307 | 41.247 / 36.761 | 0,718 → 0,407 | 0,384 / 0,443 | 0,718 → 0,403 | 0,385 / 0,440 |
| 9311 | 41.231 / 36.742 | 0,903 → 0,405 | 0,399 / 0,440 | 0,911 → 0,395 | 0,389 / 0,434 |
| 9285 | 45.341 / 41.702 | 0,563 → 0,372 | 0,345 / 0,408 | 0,569 → 0,379 | 0,352 / 0,413 |
| 9286 | 45.356 / 41.717 | 0,752 → 0,385 | 0,365 / 0,420 | 0,757 → 0,391 | 0,372 / 0,426 |

Los P95 locales en el borde son 1,44–1,86″ frente a Gaia y 1,50–1,94″ frente a PS1. Las medianas con PS1 en su posición publicada, restringiendo a movimientos <5 mas/año, quedan entre 0,418″ y 0,440″ tras el ajuste. Los P50 de Gaia sin propagar y antes del ajuste eran 0,774″, 0,927″, 0,653″ y 0,815″.

### Asociaciones por azar y efecto del radio

De 418 señales con P95 y entorno aceptable, 89 tienen un vecino en ambos catálogos, 7 solo en Gaia y 3 solo en PS1 a ≤4″. Quedan 319 sin asociación. Sin el ajuste local, 324 quedarían sin asociación y cambiaría la etiqueta de 17 señales. La vecindad angular es un veto de selección conservador en un campo denso. Una coincidencia puede ser fortuita y un objeto débil, mezclado, muy móvil o de color extremo puede escapar de ambos catálogos.

Se desplazó el conjunto en 16 ángulos para cada distancia de 40″, 80″ y 120″, manteniendo la estructura local del campo. La banda entre percentiles 5 y 95 de 48 desplazamientos describe la variación del control geométrico. Los desplazamientos comparten posiciones vecinas y no son 48 experimentos independientes.

| Radio | Con vecino observado | Media desplazada [P5–P95] | Sin vecino | Repetibles y aisladas tras los demás controles |
|---:|---:|---:|---:|---:|
| 2″ | 28 | 26,1 [19,4–32,7] | 390 | 171 |
| 3″ | 60 | 55,8 [46,0–64,7] | 358 | 158 |
| 4″ | 99 | 93,5 [82,4–102,0] | 319 | 140 |
| 6″ | 192 | 180,7 [164,7–192,7] | 226 | 104 |

A 4″ los 99 vecinos observados caen dentro de la banda del control desplazado. El número agregado es compatible con contaminación considerable por superposiciones. No se puede asignar el origen de un caso individual restando la media del control. Los cuatro casos P50 repetibles se mantienen a 6″. A 8″ quedan tres.

[Consultas y huellas de catálogos](results/validation/references.json) · [Desplazamientos](results/validation/chance.csv) · [Cortes alternativos](results/validation/thresholds.csv)

## 6. Qué se reproduce al volver a escanear el vidrio

Los cuatro escaneos perpendiculares se extrajeron con el mismo método. Se registró cada lectura contra su original y se estimó su respuesta con estrellas de ajuste. Se volvieron a medir las 935 posiciones tanto en el origen como en la compañera, 1.870 mediciones en total. Las segundas lecturas contienen 210.997, 227.106, 212.550 y 232.868 entradas SEP. Los residuos P95 en estrellas reservadas fueron 0,708″, 0,679″, 0,675″ y 0,755″. Se recuperaron 14.773 de 14.774 controles estelares utilizables y suficientemente brillantes. Este control parte de objetos ya emparejados en las dos digitalizaciones, por lo que mide la consistencia del registro y de la fotometría condicional.

Se exigieron píxeles y registro válidos, radio de ajuste <500″ y de calibración <900″. «Reaparece» exige detección SEP a ≤4″ y S/R máxima ≥5. «Ausente» requiere distancia >4″, máximo <3,5 y S/R esperada ≥10. Los demás casos utilizables quedan ambiguos. Una medición sin cobertura, píxeles o calibración suficientes se conserva con bandera separada.

| Placa | P95, entorno y sin asociación a 4″ | Reaparece | Ausente | Ambigua | Sin control suficiente | Repetida y aislada en cuatro placas |
|---|---:|---:|---:|---:|---:|---:|
| 9307 | 65 | 15 | 32 | 10 | 8 | 11 |
| 9311 | 26 | 7 | 14 | 5 | 0 | 7 |
| 9285 | 97 | 55 | 28 | 7 | 7 | 49 |
| 9286 | 131 | 78 | 43 | 1 | 9 | 73 |
| **Total** | **319** | **155** | **117** | **23** | **24** | **140** |

De las 155 que reaparecen, 148 tienen además una segunda lectura utilizable de la compañera sin SEP a ≤4″ ni máximo ≥3,5. Al exigir cobertura y esos mismos criterios de ausencia en las dos placas de la otra noche, quedan **140**. La otra noche usa mediciones forzadas y control de cobertura, sin exigir igualdad de profundidad con la noche original. No todas las fuentes constantes débiles serían observables en las cuatro exposiciones.

De los nueve perfiles P50, dos tienen un vecino moderno a 4″. De los siete restantes, LL9311-038429 y LL9285-106074 desaparecen en la segunda lectura. LL9285-205163 muestra señal fuerte (S/R 18,76, separación 0,22″) pero su calibración alcanza 929,1″, por encima de 900″. Queda fuera de la selección estricta. Entre los dos con asociación, LL9285-016144 reaparece y LL9285-107311 desaparece. Se conservan todos en la [tabla de los nueve](results/validation/review.csv).

![Segunda digitalización del origen y de la compañera para los nueve perfiles P50](results/validation/figures/relectura.png)

[Secuencia cronológica de las cuatro exposiciones](results/validation/figures/cuatro-placas.png) · [140 señales repetidas y aisladas](results/validation/repeat-isolated.csv)

## 7. Coma, orientación y anchura frente a estrellas locales

**Hipótesis operativa.** Una aberración óptica radial reconocible en las estrellas debería aparecer también en una imagen puntual formada por el mismo sistema óptico. Para que la ausencia del patrón sea informativa, primero tiene que reconocerse con regularidad en estrellas ajenas al ajuste. La coma se aproxima mediante una asimetría ponderada. No se mide directamente un coeficiente del frente de onda.

### Medición

1. El eje nominal es CRPIX − 1 = (11.407,5, 11.408,0) px, un sustituto geométrico del eje óptico. Se repite el análisis trasladándolo ±500 px en X o en Y, aproximadamente 0,13°. El radio se convierte a grados con la escala de placa, de modo que representa una distancia en el detector.
2. Sobre la señal invertida, restado el cielo de 8–12 px, se conservan intensidades con signo y se aplica un peso circular gaussiano de σ = 4 px hasta 9 px. Se corrige la coordenada de cada píxel mediante la tabla del escáner. Sean x e y las coordenadas centradas en el baricentro ponderado, y M = ⟨x² + y²⟩. El vector de asimetría es C = (⟨x(x²+y²)⟩, ⟨y(x²+y²)⟩) / M³ᐟ². La elipticidad es E = (⟨x²−y²⟩, 2⟨xy⟩) / M.
3. Se gira C al marco radial y tangencial con el ángulo φ desde el eje nominal, y E con 2φ, por la simetría de 180° de la elongación. Cᵣ positivo indica una asimetría hacia fuera. Eᵣ positivo indica elongación radial. Se guarda también el ángulo de posición respecto al radio.
4. Los controles son fuentes recurrentes aisladas a más de 14 px, con S/R ≥7, píxeles válidos y medidas en la misma placa. La vecindad exige distancia ≤2.500 px, diferencia de radio ≤1.000 px y |Δ log₁₀ F| ≤0,15, con F instrumental. Para los 319 casos hubo entre 122 y 582 controles de ajuste y entre 126 y 591 de prueba. Las medianas son 355 y 350. Distintos objetivos pueden compartir controles.
5. Para cada componente se resta la mediana de ajuste y se divide por 1,4826 MAD. Se compara la norma de los cuatro residuos con la de los controles de prueba. El rango de cola es (1 + número de controles con distancia igual o mayor) / (1 + número de controles de prueba). Se calcula otra versión usando solo las dos componentes de C. Se necesitan al menos 25 estrellas en cada grupo. Un rango <0,05 marca una forma atípica en esa comparación. La prueba empírica conserva las colas conjuntas de los controles sin asumir una gaussiana.

### Cuándo se puede usar la coma

En 4 anillos por placa se aprendió el signo de la mediana radial con 201.941 registros estelares de ajuste y se comprobó con otros 201.427 de prueba. Para habilitar la prueba individual se exigió acuerdo ≥60 % en prueba y signo coherente en ≥75 % de al menos ocho sectores con diez o más controles. Se usaron 12 sectores azimutales. Además, la fuente debe estar a ≥1° del eje y su control local ha de reproducir el signo y el 60 % de acuerdo. Si se cumplen esas condiciones, signo correcto y rango de C ≥0,05 cuentan como concordancia. El resto cuenta como discrepancia. Los umbrales son operativos y exploratorios.

| Placa, radio ≥2,75° | N de prueba | Mediana Cᵣ | 1,4826 MAD | Signo de Cᵣ [intervalo 95 %] | Signo de Eᵣ | Pérdida común por tabla |
|---|---:|---:|---:|---:|---:|---:|
| 9307 | 8.813 | −0,0014 | 0,0530 | 51,5 % [48,9–55,4] | 52,6 % | 12,0 % |
| 9311 | 9.188 | +0,0003 | 0,0458 | 49,6 % [43,4–54,1] | 57,0 % | 11,8 % |
| 9285 | 8.846 | −0,0058 | 0,0774 | 54,8 % [50,7–59,0] | 52,6 % | 11,3 % |
| 9286 | 9.027 | −0,0036 | 0,0959 | 52,8 % [50,4–55,5] | 53,6 % | 11,4 % |

Los intervalos proceden de 5.000 remuestreos de sectores completos, con signo de entrenamiento fijo. Describen la variación azimutal con solo 12 bloques. En noviembre hay indicios de una tendencia débil de conjunto. Incluso el máximo acuerdo de C en las 80 combinaciones de placa, anillo y eje probado fue 55,9 %. Ningún anillo habilitó la prueba de coma o de elongación radial. **De los 319, cero pasan, cero fallan y 319 quedan sin poder diagnóstico para el signo de la coma.** En los 26 casos a menos de 1° también rige la exclusión central.

### Qué dice la forma local por separado

| Selección | N | Forma compatible | Forma atípica | Asimetría C atípica por sí sola |
|---|---:|---:|---:|---:|
| P95, entorno y sin asociación | 319 | 243 | 76 | 39 |
| Con repetición y aislamiento | 140 | 110 | 30 | 16 |
| P50, repetición y aislamiento | 4 | 4 | 0 | 0 |

En los 319 casos la fracción con forma atípica es 23,8 % (intervalo de Wilson descriptivo del 95 % de 19,5–28,8 % si las posiciones fueran independientes). En el anillo exterior se marcan 18 de 71. Trece etiquetas cambian en alguna de las cuatro perturbaciones del eje. En los 140 casos repetidos cambian cinco. El rango mínimo de forma entre los 319 es 0,00198, mayor que 0,05/319 ≈ 0,000157. Ningún caso alcanza ese criterio familiar conservador. Los controles se solapan y la selección previa usa rasgos relacionados. Los rangos son diagnósticos de rareza local y no probabilidades de origen astronómico.

Como comprobación negativa, se marcaron 35 de 155 que reaparecen (22,6 %) y 26 de 117 que desaparecen (22,2 %). Las tasas similares muestran la limitada capacidad de la forma aislada para anticipar la repetición. El grupo que desaparece tampoco constituye una muestra etiquetada de defectos de emulsión.

![Coherencia de la asimetría y elongación, área perdida por el escáner y rangos individuales](results/validation/figures/optica.png)

[Momentos y orientación individual](results/validation/optics.csv) · [Anillos y ejes alternativos](results/validation/optical-rings.csv) · [Intervalos por sectores](results/validation/sector-bootstrap.csv)

### Perfiles radiales y segunda lectura de los cuatro casos

Siguiendo la comparación de Busko 2026a, se midió el diámetro a media altura de un perfil azimutal de 24 direcciones, muestreado cada 0,25 px e interpolado en el primer cruce de la mitad de la intensidad central. Se comparó con estrellas recurrentes a ≤6′ y diferencia absoluta ≤0,1 magnitudes instrumentales calculadas sobre la altura del pico SEP. Se exigieron cinco referencias para informar el cociente. En 302 de los 319 casos hubo suficientes controles. La mediana del cociente de FWHM fue 0,983 y 166 de 302 fueron más estrechos que su referencia. Con la ventana amplia de flujo y radio, la mediana fue 0,980 y 176 de 319 fueron más estrechos. El conjunto no muestra un estrechamiento universal. La selección inicial ya restringe la anchura.

| Identificador | AR, Dec ICRS en grados | Radio | S/R origen / máxima compañera | S/R predicha P10 | Vecino moderno más próximo | Cᵣ / mediana local | Rango de forma |
|---|---|---:|---:|---:|---:|---:|---:|
| LL9285-112485 | 7,760225 · +60,022561 | 2,370° | 12,44 / 0,40 | 12,00 | 10,00″ | −0,089 / −0,013 | 0,847 |
| LL9286-129845 | 6,646154 · +63,485728 | 1,209° | 18,48 / −0,23 | 11,53 | 10,38″ | +0,128 / −0,025 | 0,403 |
| LL9286-159223 | 5,093027 · +64,691012 | 2,594° | 17,86 / 1,57 | 14,35 | 9,88″ | +0,237 / +0,001 | 0,478 |
| LL9286-159376 | 4,981674 · +64,579820 | 2,521° | 20,15 / 1,97 | 16,88 | 6,53″ | +0,126 / −0,005 | 0,477 |

Las coordenadas incluyen el ajuste local a Gaia para la época de la placa. Las cifras decimales facilitan reproducir los cruces. La precisión efectiva se rige por los residuos de la sección 5. El valor P10 de LL9285-112485 redondeado a 12,00 es 11,9976. Elevar el umbral de 10 a 12 dejaría únicamente LL9286-159223 y LL9286-159376 entre estos cuatro.

Al advertir diferencias de flujo entre lecturas se hizo un **contraste adicional posterior a la selección**. Se dividió el cociente de amplitudes de segunda y primera lectura por la ganancia mediana estimada localmente. Se comparó su distancia absoluta a la mediana de controles con la de estrellas próximas de brillo y radio semejantes, excluidas del ajuste entre escaneos, sin obligarlas a aparecer en el catálogo de la segunda lectura.

| Identificador | N por pico | FWHM relativa | S/R al girar | N para flujo | Flujo relativo al girar [P5–P95 local] | Rango de cola |
|---|---:|---:|---:|---:|---:|---:|
| LL9285-112485 | 15 | 0,948 | 12,61 | 201 | 1,005 [0,933–1,061] | 0,847 |
| LL9286-129845 | 12 | 1,118 | 12,06 | 205 | 0,845 [0,948–1,057] | 0,0146 |
| LL9286-159223 | 11 | 0,956 | 15,47 | 123 | 1,002 [0,934–1,059] | 0,944 |
| LL9286-159376 | 14 | 0,997 | 12,51 | 107 | 0,818 [0,939–1,062] | 0,0093 |

En los 140 casos, 49 tienen rango de flujo <0,05 y 69 combinan rango ≥0,05 con forma local compatible. Los dos cambios más marcados del grupo de cuatro son advertencias instrumentales. Los rangos se examinaron después de seleccionar y no se interpretan como significaciones corregidas. La respuesta de dos lecturas de una misma exposición carece de interpretación como variabilidad celeste. En LL9285-112485 el perfil interior cae por debajo de buena parte de las estrellas de pico similar, aunque su FWHM y flujo globales estén próximos a la mediana. LL9286-159223 tiene asimetría radial positiva apreciable, con rango de C de 0,329. Ambos merecen revisión del vidrio si se dispone de él.

![Perfiles de los cuatro casos frente a las estrellas locales seleccionadas por pico](results/validation/figures/perfiles.png)

[Perfiles numéricos](results/validation/radial-profiles.csv) · [Controles de pico y flujo](results/validation/followup.csv) · [Selecciones y márgenes](results/validation/cohorts.csv)

## 8. Alcance científico

La evidencia más discriminante en estas dos noches es la desaparición al cambiar de digitalización. También se demuestra cuánto cielo se pierde al exigir soporte tabulado y anclas fotométricas suficientes. La tendencia de coma en los controles Schmidt es demasiado débil para certificar o excluir una señal particular. Este resultado se limita a esta muestra y este estimador. El resultado de Busko para un reflector con coma fuerte requiere evaluarse en su propio instrumento.

Una marca de emulsión o un defecto fijo del vidrio puede reproducirse con orientación y flujo estables. Persisten alternativas como mezclas, fuentes variables bajo los límites modernos, objetos en movimiento y trazos breves. No se contrastaron efemérides históricas ni se inspeccionó el vidrio físico. Tampoco existe una exposición simultánea independiente que confirme cualquiera de los cuatro casos. Las dos noches comparten en gran parte el campo, las placas de noviembre aportan los cuatro casos P50 repetibles y los cortes se exploraron sobre estos datos. No se deriva una tasa, una duración, una población de origen ni un límite de incidencia.

La prueba decisiva para avanzar sería una observación independiente contemporánea, o la inspección del soporte original para identificar marcas físicas. Para estimar tasas haría falta fijar los criterios antes de ampliar la muestra, validar por noches completas y medir la eficiencia hasta el último veto con modelos de la emulsión y una población explícita de eventos.

**Conclusión.** Quedan cuatro señales estrictamente seleccionadas para revisión, dos de ellas con cambios de flujo instrumentales atípicos. Cero transitorios confirmados. Todos los pasos conservan los casos rechazados o inciertos para auditoría local.
