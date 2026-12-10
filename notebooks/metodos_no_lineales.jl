### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ 57c14583-41d3-5781-8e76-a7dfed51b7d0
begin
    ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")
    import Pkg
    # Entorno persistente junto al cuaderno: fija versiones (Manifest.toml) y es reproducible.
    # Para un entorno desechable, sustituya la ruta por `mktempdir()`.
    entorno_dir = joinpath(@something(@__DIR__, pwd()), "entorno_cuadernillo")
    Pkg.activate(entorno_dir)
    if isfile(joinpath(entorno_dir, "Manifest.toml"))
        Pkg.instantiate()
    else
        Pkg.add(["PlutoUI", "Plots", "DataFrames", "BenchmarkTools"])
    end
    using PlutoUI, Plots, DataFrames, BenchmarkTools
    using Printf, Statistics
    Plots.default(size = (820, 430), framestyle = :box, linewidth = 2,
                  legend = :outertopright, minorgrid = true, fontfamily = "sans-serif")
end

# ╔═╡ 7fb868bf-b975-55ca-bfb7-0ce32723ac68
md"""
# ¿Más orden de convergencia significa más eficiencia y precisión?
### Un laboratorio numérico sobre ecuaciones no lineales en aritmética de punto flotante

**Asignatura:** Análisis Numérico I · Ciencias de la Computación

Este cuadernillo es un *laboratorio reproducible*: toda tabla, figura y cifra que aparece
en él **se calcula al ejecutarlo**. Ningún resultado numérico está escrito a mano.
Los textos interpretativos usan valores calculados (interpolados mediante la sintaxis de interpolación de Julia) o se formulan
como *hipótesis y guías de lectura* que usted debe contrastar con la salida de cada celda.

**Cómo usarlo.** Cada experimento tiene controles (selectores, deslizadores, campos de texto).
Al moverlos, Pluto reejecuta únicamente las celdas que dependen de ellos. Los controles están
conectados a los experimentos: ninguno es decorativo.
"""

# ╔═╡ a0dd9571-0a4f-5692-8e8a-95c6ca6d4a66
md"""
## Instalación y ejecución

1. Instale Julia 1.11 o una versión estable posterior (<https://julialang.org/downloads/>).
2. En la consola de Julia: `import Pkg; Pkg.add("Pluto")`.
3. Inicie Pluto: `import Pluto; Pluto.run()` y abra este archivo `.jl` desde la interfaz
   (o directamente con `Pluto.run(notebook="ruta/al/cuadernillo.jl")`).
4. La primera celda de código crea un entorno local `entorno_cuadernillo/` junto al archivo,
   instala los paquetes (PlutoUI, Plots, DataFrames, BenchmarkTools) y guarda su
   `Manifest.toml`. **Conserve esa carpeta** con el cuadernillo: fija las versiones exactas y
   hace el trabajo reproducible. La primera ejecución requiere conexión a Internet y tarda
   varios minutos (instalación y precompilación); las siguientes son mucho más rápidas.
5. Todas las celdas se ejecutan en orden reactivo; la primera carga completa puede tomar
   uno o dos minutos por la compilación de Plots.jl.

*Nota:* al contener una celda con `Pkg.activate`, Pluto desactiva su gestor de paquetes
integrado y usa el entorno declarado aquí.
"""

# ╔═╡ 8642440d-8022-5a8a-ab39-767ca5b09db6
TableOfContents(title = "Contenido", depth = 3)

# ╔═╡ 67209673-28dd-554e-867a-902201c11c3c
md"""
# Sección I. Introducción y planteamiento de la investigación

## I.1 Contextualización

Resolver `f(x) = 0` es una de las tareas más antiguas del cálculo científico. Para casi toda
función no trivial no existe una fórmula cerrada, así que se recurre a **métodos iterativos**
que generan una sucesión ``x_0, x_1, x_2, \dots`` que, bajo hipótesis adecuadas, converge a una raíz
``r``. La teoría clásica (Kincaid & Cheney, 2009; Press et al., 2007) clasifica los métodos por su
**orden de convergencia** ``p``: si ``e_n = x_n - r``, entonces ``\lvert e_{n+1}\rvert \approx \lambda\,\lvert e_n\rvert^{p}``.
Un orden mayor significa que el número de cifras correctas crece más rápido *por iteración*.

Pero un programa no ejecuta matemática ideal: ejecuta **aritmética de punto flotante** con
precisión finita, cuenta evaluaciones de funciones que tienen un costo, y se detiene con
**criterios de parada** que son aproximaciones. El orden teórico es una propiedad *asintótica*
de la sucesión ideal; el desempeño real depende además de:

* el *dato inicial* (la convergencia de casi todos estos métodos es solo **local**);
* el *costo* de cada iteración (derivadas, evaluaciones extra);
* el *redondeo* y la *cancelación* (diferencias finitas, divisores que tienden a cero);
* la *multiplicidad* de la raíz (que destruye el orden de varios métodos);
* el *criterio de parada* (residuo pequeño no es lo mismo que error pequeño).

## I.2 Pregunta de investigación

> **¿Un método con mayor orden de convergencia es necesariamente más eficiente y preciso en aritmética de punto flotante?**

"Eficiente" se mide aquí con: iteraciones, evaluaciones de ``f``, ``f'``, ``f''``, un costo total
ponderado y tiempo de ejecución. "Preciso" se mide con: error absoluto y relativo respecto de una
raíz de referencia de muy alta precisión, y con el residuo ``\lvert f(x_n)\rvert``.

## I.3 Objetivos

**Objetivo general.** Contrastar, con evidencia numérica reproducible, el orden de convergencia
teórico de siete métodos con su desempeño en `Float32`, `Float64` y `BigFloat`.

**Objetivos específicos.**

1. Derivar y justificar los métodos de bisección, Newton–Raphson, secante, punto fijo, Halley,
   Steffensen y Shamanskii, con sus hipótesis, órdenes y costos.
2. Implementarlos de forma genérica en Julia (sin bibliotecas que oculten el algoritmo), con
   historial de iteraciones, conteo de evaluaciones y clasificación del estado final.
3. Medir el orden de convergencia observado y compararlo con el teórico, incluidas las constantes asintóticas.
4. Cuantificar el efecto de la precisión de máquina (estancamiento, suelo de error, cancelación).
5. Mapear la sensibilidad al dato inicial (cuencas de atracción).
6. Comparar el costo computacional *total*, no solo por iteración.
7. Estudiar el comportamiento ante raíces múltiples y sus modificaciones.
8. Comparar criterios de parada y sus falsos positivos y negativos.

## I.4 Hipótesis experimentales

Cada hipótesis es **falsable**: el cuadernillo contiene la celda que puede refutarla.

* **H1 (orden y constantes).** En raíz simple y con alta precisión (`BigFloat`, 100 dígitos) el orden observado
  coincide con el teórico (Newton ≈ 2, Steffensen ≈ 2, Halley ≈ 3, Shamanskii ≈ ``m+1``, secante ≈ 1,618,
  bisección y punto fijo lineales) y las constantes asintóticas coinciden con las fórmulas de la Sección II.
* **H2 (precisión de máquina).** En `Float32` y `Float64` un orden mayor solo permite *llegar antes* al suelo de redondeo
  (≈ ``\varepsilon_{\text{mach}}``): no mejora la precisión alcanzable.
* **H3 (costo).** Menos iteraciones no implica menos costo. Con costos realistas de ``f'`` y ``f''`` el ranking por evaluaciones
  puede diferir del ranking por iteraciones; Shamanskii tiene un ``m`` óptimo que depende del costo de ``f'``.
* **H4 (robustez).** El tamaño de la cuenca de atracción *no* está ordenado por el orden de convergencia.
* **H5 (raíces múltiples).** En una raíz de multiplicidad ``k`` Newton y Steffensen degradan a convergencia lineal con factor ``(k-1)/k``,
  Halley con factor ``(k-1)/(k+1)``; Shamanskii no conserva el orden ``m+1``; el Newton modificado (con ``k`` conocida) y
  Newton–Schröder recuperan orden 2.
* **H6 (residuo vs. error).** Un residuo pequeño no garantiza un error pequeño: la relación depende de ``f'(r)`` y de la multiplicidad.
* **H7 (cancelación).** Las diferencias finitas y los métodos sin derivada sufren cancelación; existe un paso óptimo ``h`` y
  un suelo de error del orden de ``\sqrt{\varepsilon}`` (adelante) o ``\varepsilon^{2/3}`` (centradas).

## I.5 Métodos estudiados

| Clase | Métodos |
|:--|:--|
| Clásicos | Bisección · Newton–Raphson · Secante · Punto fijo |
| Avanzados | Halley · Steffensen · Shamanskii |
| Auxiliares (extensiones) | Newton con diferencias finitas · Steffensen estabilizado (Wagemakers & Periwal, 2025) · Newton modificado · Newton–Schröder |

Los auxiliares existen para responder preguntas concretas (costo de derivadas aproximadas,
estabilidad lejos de la raíz, raíces múltiples); no sustituyen a los siete métodos requeridos.

## I.6 Justificación de las funciones de prueba

Se usan seis funciones obligatorias y dos variantes de apoyo (Sección IV). Cada una aísla *un* fenómeno:
``f_1`` (caso ideal, raíz simple con forma cerrada), ``f_2`` (cúbica con una sola raíz real), ``f_3`` (trascendente, sin forma cerrada),
``f_4`` (raíz triple), ``f_5`` (crecimiento exponencial: overflow y malas cuencas) y ``f_6`` (raíces de magnitud ``10^{-8}``: escalas, tolerancias
absolutas contra relativas). Variantes: ``f_4^{\exp}`` (el mismo ``(x-1)^3`` desarrollado, para observar cancelación) y ``f_4^{b}``
(``(x-1)^3(x+2)``, raíz triple *genérica* donde Newton–Schröder no es trivial).

## I.7 Enfoque experimental

* **Raíz de referencia**: se calcula con 1200 bits (≈ 360 dígitos). Los errores se miden contra ella, de modo que el error de `BigFloat` con 100 dígitos también es medible.
* **Errores en `Float64`**: el historial de errores se guarda siempre como `Float64` (suficiente hasta ``10^{-300}``).
* **Registro completo**: cada ejecución devuelve iterados, residuos, errores, conteo acumulado de evaluaciones, estado y causa de terminación.
* **Estados**: `:converged`, `:stagnated`, `:diverged`, `:maxiter`, `:failure`.
"""

# ╔═╡ 9fc84bb5-a750-5fd8-a392-1f33d4ac5a6e
md"""
## Preguntas de reflexión — Sección I

1. ¿Por qué el orden de convergencia es una propiedad *asintótica* y qué significa eso para un programa que se ejecuta unas pocas iteraciones?
2. Dé un ejemplo en el que un método de orden 2 sea *peor* en la práctica que uno de orden 1.
3. ¿Por qué "error pequeño" y "residuo pequeño" no son lo mismo? Antes de hacer los experimentos, ¿puede predecir cuál de los dos es más grande para ``f_6(x)=x^2-10^{-16}`` en ``x=10^{-7}``?
4. ¿Cómo se formularía una hipótesis falsable acerca de la cuenca de atracción de Halley?
"""

# ╔═╡ d7514a77-167d-511d-a214-6370c259a1b5
md"""
# Sección II. Fundamentos teóricos

## II.0 Notación y definiciones

Sea ``f:\mathbb{R}\to\mathbb{R}`` y ``r`` una raíz, ``f(r)=0``. Para una sucesión ``(x_n)`` se definen

* **error**: ``e_n = x_n - r``; **error absoluto**: ``\lvert e_n\rvert``; **error relativo**: ``\lvert e_n\rvert/\lvert r\rvert``;
* **residuo**: ``f(x_n)``;
* **orden de convergencia** ``p\ge 1`` y **constante asintótica** ``\lambda>0``: ``\displaystyle\lim_{n\to\infty}\frac{\lvert e_{n+1}\rvert}{\lvert e_n\rvert^{p}}=\lambda``.
  Con ``p=1`` y ``\lambda<1`` la convergencia es *lineal*; si ``\lvert e_{n+1}\rvert/\lvert e_n\rvert\to 0`` es *superlineal* (Kincaid & Cheney, 2009, §1.2).

**Convergencia local, global y observada.** *Local*: hay un entorno de ``r`` tal que, si ``x_0`` está en él, ``x_n\to r``. *Global*: ``x_n\to r`` para
todo (o casi todo) ``x_0`` en un conjunto grande. *Observada*: lo que realmente hace el programa en aritmética finita. Los teoremas de este capítulo
son locales salvo que se indique lo contrario; **ninguno garantiza la convergencia desde un dato inicial arbitrario**.

**Relación error–residuo.** Por el teorema del valor medio, ``f(x)=f'(\xi)(x-r)``, de modo que
``\lvert e\rvert=\lvert f(x)\rvert/\lvert f'(\xi)\rvert``. Si ``r`` es una raíz de multiplicidad ``k`` (``f(x)=(x-r)^k h(x)``, ``h(r)\neq0``), entonces
``\lvert f(x)\rvert\approx \lvert h(r)\rvert\,\lvert e\rvert^{k}``: el residuo es *mucho menor* que el error. El residuo mide cuán cerca está ``f(x)`` de cero, no cuán cerca está ``x`` de ``r``.

**Modelo de aritmética de punto flotante.** Un número normalizado en base 2 con ``p`` bits de mantisa cumple ``\mathrm{fl}(x)=x(1+\delta)``, ``\lvert\delta\rvert\le u=\varepsilon/2``,
donde ``\varepsilon=2^{1-p}`` es el *épsilon de máquina* (distancia de 1 al siguiente flotante; `eps(T)` en Julia). Para `Float32`, ``p=24``, ``\varepsilon\approx1{,}19\times10^{-7}``; para `Float64`, ``p=53``,
``\varepsilon\approx2{,}22\times10^{-16}``; para `BigFloat` de 100 dígitos decimales se usan 333 bits, ``\varepsilon\approx10^{-100}`` (Kincaid & Cheney, 2009, §2.1; Temme, 2010, §3.1; IEEE, 2019).
Cada operación aritmética básica cumple ``\mathrm{fl}(x\odot y)=(x\odot y)(1+\delta)``. `BigFloat` **no es exacto**: tiene precisión finita (aquí 333 bits), redondea cada operación y tiene un suelo de error propio.

**Costo y eficiencia.** Si cada iteración requiere ``\theta`` evaluaciones (ponderadas por su costo relativo respecto de ``f``) y el método tiene orden ``p``, el *índice de eficiencia* es
``\mathrm{EI}=p^{1/\theta}`` (véase Traub, 1964): crecimiento de las cifras correctas **por unidad de costo**. La conjetura de Kung–Traub (1974) acota el orden de un método sin memoria que usa
``n`` evaluaciones por iteración a ``2^{n-1}``; Newton y Steffensen son óptimos en ese sentido, Halley no lo es (3 evaluaciones, orden 3 < 4).
"""

# ╔═╡ 4faf3173-dd93-5ef7-9c93-d479280d79ab
md"""
## II.1 Bisección

**Motivación.** Es el único método de la lista con convergencia *global garantizada* (bajo la hipótesis de cambio de signo) y no requiere derivadas.

**Derivación.** Sea ``f\in C[a,b]`` con ``f(a)f(b)<0``. Por el teorema del valor intermedio existe ``r\in(a,b)`` con ``f(r)=0``. Con ``[a_0,b_0]=[a,b]``, ``c_n=\tfrac12(a_n+b_n)``:
si ``f(a_n)f(c_n)\le 0`` se toma ``[a_{n+1},b_{n+1}]=[a_n,c_n]``; en otro caso ``[c_n,b_n]``. Entonces ``b_n-a_n=2^{-n}(b_0-a_0)``, ``a_n\uparrow``, ``b_n\downarrow``, ambos convergen al mismo ``r^*``,
y por continuidad ``f(r^*)^2\le 0``, es decir ``f(r^*)=0``. Además

```math
\lvert r-c_n\rvert\;\le\;\frac{b_n-a_n}{2}\;=\;\frac{b_0-a_0}{2^{\,n+1}},\qquad n\ \ge\ \log_2\frac{b_0-a_0}{\varepsilon}-1 \ \Rightarrow\ \lvert r-c_n\rvert\le\varepsilon .
```

(Kincaid & Cheney, 2009, Teorema 3.1.1.)

**Hipótesis.** ``f`` continua en ``[a,b]``, ``f(a)f(b)<0``.

**Orden.** Lineal: la *cota* se reduce exactamente a la mitad; el *error* ``\lvert c_n-r\rvert`` **no es monótono** (puede subir si el punto medio cae por casualidad lejos de ``r``). Por eso la fórmula del orden observado
``p_n`` (Sección V) *no es aplicable* a la bisección; se usa la cota.

**Costo.** 1 evaluación de ``f`` por iteración (más 2 iniciales).

**Fallos.** (i) Sin cambio de signo (raíces de multiplicidad par, o varias raíces que se compensan). (ii) Si ``f`` tiene una singularidad con cambio de signo (``1/(x-c)``) converge a la *singularidad*, no a una raíz;
por eso se verifica también el residuo. (iii) En aritmética finita el intervalo deja de poder dividirse cuando ``a`` y ``b`` son flotantes consecutivos.

**Buena práctica numérica.** El punto medio se calcula como ``a+(b-a)/2`` en vez de ``(a+b)/2``, que puede salirse del intervalo con precisión limitada (Kincaid & Cheney, 2009, §3.1).

**Raíces múltiples.** Funciona con multiplicidad impar (hay cambio de signo) con la misma tasa lineal 1/2; con multiplicidad par no puede aplicarse.
"""

# ╔═╡ 96b21c1d-8110-57a1-8cd1-60557e01e528
md"""
**Ejemplo ilustrativo (bisección sobre ``f_1(x)=x^2-2`` en ``[1,2]``).** Primeras iteraciones calculadas:
"""

# ╔═╡ b11f8edf-2aa9-5bf3-b62c-5e0443e52032
md"""
## II.2 Iteración de punto fijo

**Motivación.** Muchas ecuaciones se escriben naturalmente como ``x=g(x)``. Toda ecuación ``f(x)=0`` admite infinitas reformulaciones; la más simple es ``g(x)=x-\lambda f(x)`` (relajación). Newton es el caso ``g(x)=x-f(x)/f'(x)``.

**Derivación.** Se define ``x_{n+1}=g(x_n)``. Si ``x_n\to s`` y ``g`` es continua, ``s=g(s)``. Si ``g`` es **contractiva**, ``\lvert g(x)-g(y)\rvert\le L\lvert x-y\rvert`` con ``L<1`` sobre un cerrado ``C`` con ``g(C)\subset C``, el **teorema de la
aplicación contractiva** garantiza un único punto fijo y la convergencia desde cualquier ``x_0\in C`` (Kincaid & Cheney, 2009, Teorema 3.4.1; demostración con serie geométrica ``\sum L^n\lvert x_1-x_0\rvert``). Para ``g\in C^1``,

```math
e_{n+1}=x_{n+1}-s=g(x_n)-g(s)=g'(\xi_n)\,e_n .
```

**Orden.** Si ``0<\lvert g'(s)\rvert<1``: lineal con ``\lambda=\lvert g'(s)\rvert``. Si ``g'(s)=\dots=g^{(q-1)}(s)=0`` y ``g^{(q)}(s)\ne0``: orden ``q`` con ``\lambda=\lvert g^{(q)}(s)\rvert/q!``.
Para ``g=x-\lambda f`` con ``f'(r)\neq 0``, la convergencia local exige ``\lvert 1-\lambda f'(r)\rvert<1``.

**Costo.** Una evaluación de ``g`` por iteración (aquí ``g`` cuesta una evaluación de ``f``).

**Fallos.** ``\lvert g'(s)\rvert\ge 1`` (repulsor; si es 1 exactamente, ciclos o convergencia sublineal); ``g`` fuera de su dominio (``\arccos`` con argumento mayor que 1);
elegir ``\lambda`` con el signo o la escala equivocados (para ``f_6`` el factor correcto es ``\lambda\sim10^{7}``: la escala de ``f'(r)=2\cdot10^{-8}``).

**Raíces múltiples.** Si ``f'(r)=0``, entonces ``g'(r)=1-\lambda f'(r)=1``: la convergencia es *sublineal* (por ejemplo ``e_{n+1}=e_n-\lambda e_n^3`` da ``e_n\sim n^{-1/2}``).
"""

# ╔═╡ ea324a87-c5f1-53e1-a609-3ab12dc62aad
md"""
**Ejemplo ilustrativo (``f_3(x)=\cos x-x``, ``g(x)=\cos x``).** Aquí ``g'(r)=-\sin r\approx-0{,}674``; se espera una tasa lineal con signo alternante:
"""

# ╔═╡ 50bd0cd9-462d-52b4-a3bd-fc05f49f90af
md"""
## II.3 Newton–Raphson

**Motivación.** Sustituir ``f`` por su linealización en el iterado actual y tomar la raíz de la recta tangente.

**Derivación.** Por el teorema de Taylor, ``0=f(r)=f(x_n)+f'(x_n)(r-x_n)+\tfrac12 f''(\xi_n)(r-x_n)^2``. Despreciando el término cuadrático y despejando,

```math
x_{n+1}=x_n-\frac{f(x_n)}{f'(x_n)} .
```

Sin despreciarlo: ``x_{n+1}-r=\dfrac{f''(\xi_n)}{2f'(x_n)}\,e_n^2``, la **ecuación del error** (Kincaid & Cheney, 2009, §3.2).

**Hipótesis y teorema local.** Si ``f''`` es continua y ``r`` es raíz simple (``f'(r)\ne0``), existen ``\delta>0`` y ``C`` con ``\lvert e_{n+1}\rvert\le C\,e_n^2`` siempre que ``\lvert e_0\rvert\le\delta``
(Kincaid & Cheney, 2009, Teorema 3.2.1). Si ``\lVert f'(x)^{-1}\rVert\le B`` y ``f'`` es Lipschitz con constante ``M`` cerca de ``r``, basta ``\lvert e_0\rvert<2/(BM)`` (Bindel, 2026).
Con ``a_k:=f^{(k)}(r)/(k!\,f'(r))``, la constante asintótica es ``\lambda_{\text{Newton}}=\lvert a_2\rvert=\lvert f''(r)/(2f'(r))\rvert``.

**Teorema global (caso particular).** Si ``f\in C^2(\mathbb{R})`` es creciente, convexa y tiene un cero, este es único y Newton converge desde *cualquier* ``x_0`` (Kincaid & Cheney, 2009, Teorema 3.2.2). **Cuidado:** esto es una afirmación sobre la
sucesión *exacta*. ``f_5(x)=e^x-10`` cumple las hipótesis, pero en `Float64` desde ``x_0=-5`` el primer paso salta a ``x\approx1478`` y ``e^{1478}`` desborda: el teorema no dice nada sobre la implementación (Experimento 3).

**Costo.** ``f`` y ``f'`` por iteración. **Fallos.** ``f'(x_n)=0``; ciclos (``\arctan x`` diverge desde ``\lvert x_0\rvert`` grande); saltos lejanos; derivada mal calculada.

**Raíces múltiples.** Newton es el punto fijo con ``g=x-f/f'``, ``g'(x)=f f''/f'^2``. Si ``f=(x-r)^kh``, entonces ``f f''/f'^2\to (k-1)/k`` cuando ``x\to r``: convergencia **lineal** con factor ``(k-1)/k``
(1/2 para ``k=2``, 2/3 para ``k=3``).

**Derivada aproximada.** Si ``f'`` se reemplaza por una diferencia finita con paso fijo ``h``, el error satisface ``\lVert e_{n+1}\rVert=O(h\lVert e_n\rVert)+O(\lVert e_n\rVert^2)`` (Bindel, 2026): el orden cuadrático
se pierde a menos que ``h\to0`` con ``e_n``, y entonces aparece cancelación. Este cuadernillo las implementa (adelante y centradas) para cuantificar su costo (2 y 3 evaluaciones de ``f`` por iteración).
"""

# ╔═╡ 52fa05c7-e4cf-53c3-9332-fa5166182646
md"""
**Ejemplo ilustrativo (Newton sobre ``f_1``, 100 dígitos).** La duplicación aproximada de cifras correctas es visible en la columna del error:
"""

# ╔═╡ f1d1222f-cdbf-5234-a262-abce08c7473c
md"""
## II.4 Secante

**Motivación.** Evitar ``f'`` reutilizando la información de la iteración anterior.

**Derivación.** Se reemplaza ``f'(x_n)`` por el cociente en diferencias ``\dfrac{f(x_n)-f(x_{n-1})}{x_n-x_{n-1}}``:

```math
x_{n+1}=x_n-f(x_n)\,\frac{x_n-x_{n-1}}{f(x_n)-f(x_{n-1})} .
```

**Error y orden.** Con ``e_n=x_n-r`` y Taylor se obtiene ``e_{n+1}\approx a_2\,e_n e_{n-1}`` (Kincaid & Cheney, 2009, §3.3). Si ``\lvert e_{n+1}\rvert\sim A\lvert e_n\rvert^{\alpha}``, entonces ``\lvert e_{n-1}\rvert\sim(\lvert e_n\rvert/A)^{1/\alpha}``
y, igualando exponentes, ``\alpha=1+1/\alpha``, es decir ``\alpha^2=\alpha+1``, ``\alpha=(1+\sqrt5)/2\approx1{,}618``, con ``A=\lvert a_2\rvert^{\alpha-1}=\lvert a_2\rvert^{0{,}618}``.

**Costo.** Una evaluación de ``f`` por iteración (con *memoria* de dos puntos); dos evaluaciones al inicio. **Hipótesis.** ``f\in C^2``, raíz simple, ``x_0,x_1`` cercanos a ``r``.

**Fallos.** ``f(x_n)=f(x_{n-1})`` (división por cero); no mantiene el corchete (puede salirse de la región de interés); un punto inicial doble ``x_0=x_1`` es degenerado.
**Raíces múltiples.** Pierde el orden 1,618 (Experimento 5).
"""

# ╔═╡ 19a6b7c5-96fb-5736-b2b1-3a1886a99be6
md"""
**Ejemplo ilustrativo (secante sobre ``f_1``, 100 dígitos):**
"""

# ╔═╡ 5ff88b82-ddfa-5121-a286-f3005ab0e962
md"""
## II.5 Steffensen

**Motivación.** Un método *sin derivadas* con convergencia cuadrática, usando solo dos evaluaciones de ``f`` por iteración y **sin memoria** (Steffensen, 1933).

**Derivación.** Newton con la derivada reemplazada por una diferencia dividida de paso ``h_n=f(x_n)``:

```math
\Gamma_n=\frac{f\bigl(x_n+f(x_n)\bigr)-f(x_n)}{f(x_n)},\qquad x_{n+1}=x_n-\frac{f(x_n)}{\Gamma_n}=x_n-\frac{f(x_n)^2}{f\bigl(x_n+f(x_n)\bigr)-f(x_n)} .
```

**Orden.** Por Taylor, ``\Gamma_n=f'(x_n)+\tfrac12 f''(x_n)f(x_n)+O(f^2)=f'(x_n)(1+\delta_n)``, con ``\delta_n\approx\tfrac12 f''(r)\,e_n``. El paso de Steffensen es entonces el de Newton con la pendiente perturbada
en la cantidad relativa ``\delta_n=O(e_n)``; como el paso mide ``\approx e_n``, la perturbación aporta ``e_n\delta_n=O(e_n^2)``. Sumando ambos efectos,

```math
e_{n+1}\;\approx\;a_2\,(1+f'(r))\,e_n^2 ,\qquad a_2=\frac{f''(r)}{2f'(r)} .
```

La constante ``a_2(1+f'(r))`` se contrasta con el experimento en la Sección V. Es un método **óptimo** en el sentido de Kung–Traub (2 evaluaciones, orden 2).

**Variante estabilizada.** Lejos de la raíz ``h_n=f(x_n)`` puede ser enorme o minúsculo, lo que estropea la estimación de la derivada; Wagemakers y Periwal (2025) sustituyen ``h_n`` por ``g(f(x_n))`` con ``g(0)=0``,
``g'(0)\neq0`` (por ejemplo ``g=\tanh``). Cerca de la raíz ``g(f)\approx f`` y se conserva el orden 2. Aquí se implementan ``g=\tanh`` y ``g(v)=\operatorname{clamp}(v,-1,1)``.
*Observación sobre la fuente:* el preprint escribe ``g_2(x)=\max(\lvert x\rvert,1)\,\mathrm{sign}(x)``; con ``\max`` se tendría ``g_2'(0)=0``, contradiciendo las hipótesis que el propio artículo usa y su afirmación de que ``g_1`` y ``g_2`` tienen forma parecida.
Por eso se implementa la versión con ``\min``/``clamp`` (*presunta errata; verifique contra el original*).

**Costo.** 2 evaluaciones de ``f`` por iteración.
**Fallos.** Cuando ``x_n+h_n=x_n`` en punto flotante (``\lvert f(x_n)\rvert<\varepsilon\lvert x_n\rvert/2``) la diferencia dividida es ``0/0``: **cancelación**. También ``f(x_n+h_n)=f(x_n)``.
**Raíces múltiples.** Con ``f=(x-r)^k``: ``f(x+f)-f\approx k\,e^{2k-1}``, el paso vale ``\approx e/k`` y el factor lineal es ``(k-1)/k``, como Newton.
"""

# ╔═╡ e964c82d-21a2-591f-b42a-60ee8f764460
md"""
**Ejemplo ilustrativo (Steffensen sobre ``f_1``, 100 dígitos):**
"""

# ╔═╡ 7105ba86-fd84-5cad-ad09-d0659258078c
md"""
## II.6 Halley

**Motivación.** Usar también la curvatura (``f''``) para lograr orden 3 (Halley, 1694; Scavo & Thoo, 1995).

**Derivación.** De ``0=f+f'h+\tfrac12f''h^2`` con ``h=r-x_n`` (aprox.), se factoriza ``h(f'+\tfrac12f''h)=-f`` y se sustituye ``h\approx-f/f'`` en el paréntesis:

```math
h=-\frac{f}{f'-\dfrac{f f''}{2f'}}\quad\Longrightarrow\quad x_{n+1}=x_n-\frac{2f(x_n)f'(x_n)}{2f'(x_n)^2-f(x_n)f''(x_n)} .
```

Forma equivalente numéricamente preferible: con ``u=f/f'``, ``x_{n+1}=x_n-u/\bigl(1-u\,f''/(2f')\bigr)`` (Press et al., 2007, §9.4.2). **Interpretación:** Halley es Newton aplicado a ``F=f/\sqrt{f'}`` (donde ``f'>0``).
En efecto, ``F'=\dfrac{2f'^2-ff''}{2f'^{3/2}}`` y ``F/F'=\dfrac{2ff'}{2f'^2-ff''}`` (Gander, 1985).

**Orden y constante.** Orden 3 en raíz simple con ``\lvert e_{n+1}\rvert\approx\lvert a_2^2-a_3\rvert\,\lvert e_n\rvert^3``, donde ``a_3=f'''(r)/(6f'(r))`` (Gander, 1985).

**Costo.** ``f``, ``f'``, ``f''`` por iteración. Con costos iguales, ``\mathrm{EI}=3^{1/3}\approx1{,}442>2^{1/2}\approx1{,}414``: ventaja pequeña que desaparece si ``f''`` es más cara que ``f'``. Press et al. (2007) advierten que
no hay razón para esperar una cuenca de convergencia mayor que la de Newton.

**Fallos.** Denominador nulo (``f'(x_n)=0`` o ``u f''=2f'``); requiere ``f\in C^3``; mayor sensibilidad a errores en ``f''``.
**Raíces múltiples.** Con ``f=(x-r)^k``: ``u=e/k`` y ``f f''/(2f'^2)=(k-1)/(2k)``, de donde ``e_{n+1}=\dfrac{k-1}{k+1}\,e_n``: **lineal**, con factor ``1/2`` para ``k=3``.
"""

# ╔═╡ 29024320-7341-509b-ad97-0682c9a4003a
md"""
**Ejemplo ilustrativo (Halley sobre ``f_1``, 100 dígitos):**
"""

# ╔═╡ 8cf87e88-8355-57c4-b2b9-d477b061df65
md"""
## II.7 Iteración de Shamanskii

**Motivación.** Calcular ``f'`` puede ser muy caro (matriz jacobiana en dimensión alta). Shamanskii (1967) *reutiliza* la derivada del inicio de cada ciclo externo durante ``m`` pasos internos; ``m=1`` es Newton y ``m\to\infty`` es la iteración *cuerda* (chord).
(Kelley, 1995; Bindel, 2026).

**Algoritmo.** Dado ``x_k``, se calcula ``d=f'(x_k)`` una vez y

```math
y_0=x_k,\qquad y_{j+1}=y_j-\frac{f(y_j)}{d}\quad(j=0,\dots,m-1),\qquad x_{k+1}=y_m .
```

**Orden ``m+1``.** Sea ``\varepsilon_j=y_j-r`` y ``e=e_k``. El primer paso es exactamente un paso de Newton: ``\varepsilon_1\approx a_2e^2``. Para ``j\ge1``, como ``f(y)=f'(r)(\varepsilon+a_2\varepsilon^2+\dots)`` y
``d=f'(r)(1+2a_2e+\dots)``,

```math
\varepsilon_{j+1}=\varepsilon_j-\frac{\varepsilon_j+a_2\varepsilon_j^2}{1+2a_2e}\approx 2a_2\,e\,\varepsilon_j .
```

Cada paso interno multiplica el error por ``\approx2a_2e``, de modo que ``e_{k+1}=\varepsilon_m\approx2^{m-1}a_2^{\,m}\,e_k^{\,m+1}``: orden ``m+1`` y constante ``2^{m-1}\lvert a_2\rvert^m``.
(Para ``m=2`` la constante es ``2a_2^2``.) Esto requiere que ``e_k`` sea suficientemente pequeño y ``f'(r)\neq0``.

**Costo por iteración externa.** ``1`` evaluación de ``f'`` y ``m`` de ``f``. Con ``f'`` de costo relativo ``w``: ``\theta=m+w`` y ``\mathrm{EI}=(m+1)^{1/(m+w)}`` (``m=1`` es Newton). Si ``f'`` es mucho más cara que ``f`` (``w\gg1``), un ``m>1`` puede ganar.

**Fallos.** Los de Newton y, además, una derivada "vieja": si ``x_k`` está lejos de ``r`` la pendiente congelada es mala y los pasos internos pueden empeorar el iterado.
**Raíces múltiples.** Con ``f=(x-r)^k`` y ``a_j=\varepsilon_j/e_0``: ``a_{j+1}=a_j-a_j^k/k``; el factor lineal por ciclo es ``a_m``. Es **lineal**, no de orden ``m+1`` (para ``k=3``: 0,667; 0,568; 0,507; … para ``m=1,2,3,\dots``).
"""

# ╔═╡ a9766668-432a-582d-8fad-9333c54529e9
md"""
**Ejemplo ilustrativo (Shamanskii ``m=2`` sobre ``f_1``, 100 dígitos).** Se espera orden 3 y constante ``2a_2^2=0{,}25``:
"""

# ╔═╡ 8793f900-e9de-59b8-acad-efefd53b1cea
md"""
## II.8 Raíces múltiples y modificaciones

Si ``f(x)=(x-r)^k h(x)`` con ``h(r)\ne0`` y ``k\ge2``, entonces ``f(r)=f'(r)=0`` y se rompen las hipótesis de Newton, Halley, Steffensen y Shamanskii (todas dividen, directa o indirectamente, por ``f'``).

**Mal condicionamiento de la raíz.** Si ``f`` se perturba en ``\eta`` (por ejemplo por redondeo en su evaluación), la raíz se mueve ``\approx(\eta/\lvert h(r)\rvert)^{1/k}``: con ``k=3`` y ``\eta=10^{-16}``, ``\approx4{,}6\times10^{-6}``.
Ningún algoritmo puede hacerlo mejor sin cambiar la formulación: es un límite del *problema*, no del método (véanse los experimentos con ``f_4`` y ``f_4^{\exp}``).

**Factores lineales teóricos para ``f=(x-r)^k``** (derivados arriba y comprobados en la Sección IX):

* Newton y Steffensen: ``(k-1)/k``.
* Halley: ``(k-1)/(k+1)``.
* Shamanskii con ``m`` pasos internos: ``a_m`` de la recurrencia ``a_0=1``, ``a_{j+1}=a_j-a_j^k/k``.

**Modificaciones que recuperan orden 2.**

* **Newton modificado** (multiplicidad ``k`` conocida): ``x_{n+1}=x_n-k\,f(x_n)/f'(x_n)``. Como ``g'(r)=0``, la convergencia es cuadrática.
* **Newton–Schröder** (``k`` desconocida): ``u=f/f'`` tiene una raíz *simple* en ``r``; Newton sobre ``u`` da ``x_{n+1}=x_n-\dfrac{f f'}{f'^2-ff''}``. Cuesta ``f''`` y empeora la cancelación, pues ``f`` y ``f'`` tienden ambos a cero.
  Para ``f=(x-1)^3`` exacto lo resuelve en un paso (artefacto de ser una potencia pura); por eso se usa también ``f_4^{b}=(x-1)^3(x+2)``.
"""

# ╔═╡ 1fd6a525-71d1-5148-abdb-c87b47cc0d4b
md"""
**Tabla teórica de factores lineales** (calculada con las fórmulas anteriores):
"""

# ╔═╡ 082a1324-c35f-560d-bc0e-9119e374c147
md"""
## II.9 Resumen comparativo y eficiencia
"""

# ╔═╡ 5e8b0c2e-d6ce-5e1b-98b4-a292622c9733
begin
    DataFrame(
        metodo = ["Bisección", "Punto fijo", "Newton", "Secante", "Steffensen", "Halley", "Shamanskii (m)", "Newton modificado", "Newton–Schröder"],
        orden_raiz_simple = ["1 (factor ½ en la cota)", "1 (|g′(r)|) o ≥2 si g′(r)=0", "2", "(1+√5)/2 ≈ 1,618", "2", "3", "m+1", "2 (k conocida)", "2"],
        evaluaciones_por_iter = ["1 f", "1 g", "1 f + 1 f′", "1 f (con memoria)", "2 f", "1 f + 1 f′ + 1 f″", "m f + 1 f′", "1 f + 1 f′", "1 f + 1 f′ + 1 f″"],
        constante_asintotica = ["½", "|g′(r)|", "|a₂|", "|a₂|^0,618", "|a₂|(1+f′(r))", "|a₂² − a₃|", "2^(m−1)|a₂|^m", "—", "—"],
        convergencia = ["global (con cambio de signo)", "local (contractiva)", "local", "local", "local", "local", "local", "local", "local"],
        requiere = ["f continua, f(a)f(b)<0", "g", "f ∈ C², f′(r)≠0", "dos puntos iniciales", "solo f", "f ∈ C³, f′(r)≠0", "f ∈ C², f′(r)≠0", "multiplicidad k", "f ∈ C²"],
        raiz_multiple = ["lineal si k impar; no aplica si k par", "sublineal", "lineal (k−1)/k", "pierde 1,618", "lineal (k−1)/k", "lineal (k−1)/(k+1)", "lineal (a_m)", "cuadrática", "cuadrática"])
end

# ╔═╡ 4ac692c3-af77-5f4a-9310-5855367a95e0
md"""
**Índice de eficiencia interactivo.** ``\mathrm{EI}=p^{1/\theta}`` con ``\theta`` el número de evaluaciones ponderadas por iteración. Ajuste el costo relativo de ``f'`` y ``f''`` respecto de ``f``
(1 significa "igual de cara"):

Costo de ``f'`` / costo de ``f``: $(@bind ei_w Slider(0.25:0.25:6.0, default = 1.0, show_value = true)) &nbsp;&nbsp;
Costo de ``f''`` / costo de ``f``: $(@bind ei_w2 Slider(0.25:0.25:6.0, default = 1.0, show_value = true))
"""

# ╔═╡ 6b3f87a0-9688-591f-a9cb-91a596b7cf78
begin
    begin
        ei_phi = (1 + sqrt(5)) / 2
        ei_rows = [
            (metodo = "Newton", p = 2.0, theta = 1 + ei_w),
            (metodo = "Secante", p = ei_phi, theta = 1.0),
            (metodo = "Steffensen", p = 2.0, theta = 2.0),
            (metodo = "Halley", p = 3.0, theta = 1 + ei_w + ei_w2),
            (metodo = "Shamanskii m=2", p = 3.0, theta = 2 + ei_w),
            (metodo = "Shamanskii m=3", p = 4.0, theta = 3 + ei_w),
            (metodo = "Shamanskii m=4", p = 5.0, theta = 4 + ei_w),
            (metodo = "Shamanskii m=6", p = 7.0, theta = 6 + ei_w),
        ]
        ei_df = DataFrame(ei_rows)
        ei_df.EI = ei_df.p .^ (1 ./ ei_df.theta)
        sort!(ei_df, :EI, rev = true)
        ei_df
    end
end

# ╔═╡ 1bf721b7-393f-50e2-8738-85ffb54cd8ac
begin
    bar(ei_df.metodo, ei_df.EI; xlabel = "método", ylabel = "EI = p^(1/θ)", legend = false,
        title = "Índice de eficiencia teórico (costos relativos w(f′)=$(ei_w), w(f″)=$(ei_w2))",
        xrotation = 25, bottom_margin = 8Plots.mm, ylims = (1.0, maximum(ei_df.EI) * 1.05))
end

# ╔═╡ 1d20cade-ac31-53f4-a091-a990c02aa421
md"""
**Lectura.** El EI es un criterio *asintótico y de orden de magnitud*: ignora la región preasintótica, la cancelación y el costo real de memoria. Con ``w(f')=w(f'')=1`` la secante (``\mathrm{EI}=1{,}618``)
supera a Newton y Halley *si* sus iteraciones se pueden hacer asintóticas; en el Experimento 4 se contrasta con costos medidos. Si ``f'`` es barata (``w\to0``), Newton se aproxima a ``2``; si es cara, Shamanskii con ``m>1`` gana.

## Preguntas de reflexión — Sección II

1. Explique por qué ``e_{n+1}=a_2e_n^2`` y ``e_{n+1}=a_2e_ne_{n-1}`` conducen a órdenes distintos aunque ambos usen la misma constante ``a_2``.
2. Si Halley tiene orden 3 pero requiere ``f''``, ¿para qué relación de costos supera a Newton en EI? (Resuélvalo con el control de arriba.)
3. ¿Por qué el teorema global de Newton para funciones convexas crecientes no impide el desbordamiento en ``f_5``?
4. Justifique que la cota de la bisección puede ser cierta aunque el error no decrezca monótonamente.
5. Para ``f=(x-1)^2`` demuestre el factor ``1/3`` de Halley y el factor ``1/2`` de Newton.
"""

# ╔═╡ 128bbb43-05ed-5098-a1bc-472c51668b67
md"""
# Sección III. Implementación en Julia

## III.1 Decisiones de diseño

* **Genericidad.** Todo el código usa `T <: AbstractFloat` y literales enteros (`2x`, `x^2 - 2`), de modo que la misma función funciona con `Float32`, `Float64` y `BigFloat` **sin cambios** y sin promociones accidentales
  (un literal como `1e-16` sería `Float64` y contaminaría `Float32`; las constantes se construyen con `const_in(T, num, den)`).
* **Un solo bucle.** Los métodos "abiertos" solo definen *un paso* `step(x, fx) -> (x_nuevo, f(x_nuevo))`; el control de iteración, criterios de parada, detección de estancamiento y registro viven en una única función `drive`.
  Así los criterios se comparan en igualdad de condiciones y el código no se duplica.
* **Conteo exacto de evaluaciones.** `f`, `f'`, `f''` y `g` se invocan solo a través de envoltorios que incrementan contadores (`Evals`). El residuo "diagnóstico" de punto fijo se evalúa *sin* contarse (así el costo del método es el de `g`).
* **Estados.** `:converged`, `:stagnated` (``x_{n+1}=x_n`` o ciclo de período 2 sin cumplir la tolerancia), `:diverged` (``\lvert x\rvert>10^{30}``), `:maxiter` y `:failure` (valores no finitos, derivada nula, denominador nulo, `DomainError`, falta de cambio de signo).
* **Precisión.** `BigFloat` usa 333 bits (≈100 dígitos) **solo dentro de** `with_precision`, que usa `setprecision(f, BigFloat, bits)` y no modifica el estado global.
* **No se usan bibliotecas de raíces** (`Roots.jl`, etc.): el algoritmo estudiado es el escrito aquí.
"""

# ╔═╡ 9f23db8e-3727-5a1e-837c-2e9246f7fdd7
begin
    const BITS_PER_DIGIT = log2(10.0)
    const REFBITS = 1200          # bits de las raíces de referencia (~360 dígitos decimales)

    """
        with_precision(f, T; digits=100)

    Ejecuta `f()` con la precisión adecuada para el tipo `T`. Para `BigFloat` fija `ceil(digits*log2(10))` bits
    solo durante la llamada (sin tocar el estado global); para `Float32`/`Float64` simplemente ejecuta `f()`.
    """
    function with_precision(f::Function, ::Type{T}; digits::Int = 100) where {T<:AbstractFloat}
        if T === BigFloat
            return setprecision(f, BigFloat, ceil(Int, digits * BITS_PER_DIGIT))
        end
        return f()
    end

    "Formatea un flotante con `sig` cifras significativas en notación científica (robusto para `BigFloat`)."
    function fmt(x::AbstractFloat; sig::Int = 17)
        try
            return Printf.format(Printf.Format("%." * string(sig - 1) * "e"), x)
        catch
            return string(Float64(x))
        end
    end

    "Sustituye ceros y valores no finitos por `NaN` para poder dibujarlos en escala logarítmica."
    logsafe(v) = [(isfinite(e) && e > 0) ? Float64(e) : NaN for e in v]
end

# ╔═╡ 43db0e9a-08a8-536b-9463-8e8f496477ac
begin
    "Error numérico que interrumpe un método (denominador nulo, derivada nula, falta de cambio de signo...)."
    struct BreakdownError <: Exception
        reason::Symbol
    end

    "Contadores de evaluaciones: `f`, `f'`, `f''` y `g` (punto fijo)."
    mutable struct Evals
        nf::Int
        ndf::Int
        nd2f::Int
        ng::Int
    end
    Evals() = Evals(0, 0, 0, 0)

    """
    Criterios de parada y límites. Una tolerancia `0.0` desactiva el criterio.

    * `tolf`    : ``|f(x_n)| < tolf``  (residuo)
    * `tolx`    : ``|x_{n+1}-x_n| < tolx``  (incremento absoluto)
    * `tolrel`  : ``|x_{n+1}-x_n| / max(1,|x_{n+1}|) < tolrel``
    * `tolerr`  : ``|x_n - r| < tolerr``  (solo experimental: usa la raíz de referencia)
    """
    Base.@kwdef struct StopRule
        tolf::Float64 = 0.0
        tolx::Float64 = 0.0
        tolrel::Float64 = 0.0
        tolerr::Float64 = 0.0
        maxiter::Int = 100
        detect_stagnation::Bool = true
        divergence::Float64 = 1.0e30
        track_error::Bool = true
    end

    "Problema listo para resolver en el tipo `T`: funciones, derivadas, formas de punto fijo y raíz de referencia."
    struct Problem{T<:AbstractFloat}
        key::Symbol
        f::Function
        df::Function
        d2f::Function
        d3f::Function
        forms::Vector{Tuple{String,Function}}
        rref::BigFloat
        rabs::Float64
        bracket::Tuple{T,T}
        mult::Int
    end

    "Resultado completo de una ejecución: historial de iterados, residuos, errores y evaluaciones acumuladas."
    struct SolveResult{T<:AbstractFloat}
        method::String
        status::Symbol
        reason::Symbol
        x::Vector{T}
        fx::Vector{T}
        err::Vector{Float64}
        hist::Vector{NTuple{4,Int}}
        iters::Int
        eps::Float64
        rabs::Float64
        tname::String
    end
end

# ╔═╡ 498555ef-ecb0-5511-b8d6-1f9973428c75
md"""
## III.2 El bucle de iteración `drive`

Tras cada paso se aplican, **en este orden**: (1) valores no finitos → `:failure`; (2) registro; (3) divergencia; (4) criterios de convergencia activos;
(5) estancamiento (``x_{n+1}=x_n`` exacto o ``x_{n+1}=x_{n-1}``). El orden importa: un incremento nulo *con* tolerancia activa se cuenta como convergencia, no como estancamiento.
"""

# ╔═╡ ea01108a-db90-52bb-8df3-d0d108e038ec
begin
    "Evalúa los criterios de convergencia activos; devuelve la causa (`Symbol`) o `:none`."
    function stop_reason(rule::StopRule, ::Type{T}, xnew, fxnew, dx, err::Float64) where {T<:AbstractFloat}
        if fxnew == 0
            return :exact_zero
        elseif rule.tolf > 0 && abs(fxnew) < T(rule.tolf)
            return :residual
        elseif rule.tolx > 0 && dx < T(rule.tolx)
            return :step
        elseif rule.tolrel > 0 && dx / max(one(T), abs(xnew)) < T(rule.tolrel)
            return :relstep
        elseif rule.tolerr > 0 && isfinite(err) && err < rule.tolerr
            return :error
        end
        return :none
    end

    """
        drive(nombre, p, rule, step, xs0, fxs0, ev)

    Bucle común. `step(x, fx)` debe devolver `(x_nuevo, f(x_nuevo))` y puede lanzar `BreakdownError`
    o `DomainError` (se registran como `:failure`). `xs0`/`fxs0` son los iterados iniciales ya evaluados.
    """
    function drive(name::String, p::Problem{T}, rule::StopRule, step::Function,
                   xs0::Vector{T}, fxs0::Vector{T}, ev::Evals) where {T<:AbstractFloat}
        xs = copy(xs0)
        fxs = copy(fxs0)
        errs = Float64[]
        hist = NTuple{4,Int}[]
        for x in xs0
            push!(errs, rule.track_error ? Float64(abs(x - p.rref)) : NaN)
            push!(hist, (ev.nf, ev.ndf, ev.nd2f, ev.ng))
        end
        status = :maxiter
        reason = :maxiter
        r0 = stop_reason(rule, T, xs[end], fxs[end], T(Inf), errs[end])
        if r0 !== :none
            status = :converged
            reason = r0
        else
            try
                for k in 1:rule.maxiter
                    x = xs[end]
                    fx = fxs[end]
                    xnew, fxnew = step(x, fx)
                    if !(isfinite(xnew) && isfinite(fxnew))
                        status = :failure
                        reason = :nonfinite
                        break
                    end
                    push!(xs, xnew)
                    push!(fxs, fxnew)
                    push!(errs, rule.track_error ? Float64(abs(xnew - p.rref)) : NaN)
                    push!(hist, (ev.nf, ev.ndf, ev.nd2f, ev.ng))
                    dx = abs(xnew - x)
                    if abs(xnew) > rule.divergence
                        status = :diverged
                        reason = :blowup
                        break
                    end
                    rs = stop_reason(rule, T, xnew, fxnew, dx, errs[end])
                    if rs !== :none
                        status = :converged
                        reason = rs
                        break
                    end
                    if rule.detect_stagnation
                        if xnew == x
                            status = :stagnated
                            reason = :no_change
                            break
                        elseif length(xs) >= 3 && xnew == xs[end-2]
                            status = :stagnated
                            reason = :cycle2
                            break
                        end
                    end
                end
            catch ex
                if ex isa BreakdownError
                    status = :failure
                    reason = ex.reason
                elseif ex isa DomainError
                    status = :failure
                    reason = :domain_error
                else
                    rethrow()
                end
            end
        end
        iters = length(xs) - length(xs0)
        return SolveResult(name, status, reason, xs, fxs, errs, hist, iters, Float64(eps(T)), p.rabs, string(T))
    end
end

# ╔═╡ f7ee6d93-b24c-56ce-b4a2-6c61d6a9f89f
md"""
## III.3 Los métodos

Cada método es una función `solve_*(p, x0; rule, ...)` que construye su `step` y llama a `drive`. Las funciones tienen nombres distintos porque Pluto no permite extender una misma función
desde varias celdas; un único *despachador* (`solve`) las agrupa más abajo.
"""

# ╔═╡ d27f26c5-d6cd-57f8-b503-c3cace536e50
begin
    """
        solve_bisection(p, x0; rule, bracket=nothing)

    Bisección sobre `bracket = (a,b)` (por defecto el del problema). El punto medio se calcula como `a + (b-a)/2`.
    El iterado ``x_n`` es el punto medio del n-ésimo intervalo. `x0` se ignora.
    Falla (`:no_bracket`) si `f(a)` y `f(b)` tienen el mismo signo.
    """
    function solve_bisection(p::Problem{T}, x0 = nothing; rule::StopRule = StopRule(), bracket = nothing, kw...) where {T<:AbstractFloat}
        a, b = bracket === nothing ? p.bracket : (T(bracket[1]), T(bracket[2]))
        ev = Evals()
        F(x) = (ev.nf += 1; p.f(x))
        fa = F(a)
        fb = F(b)
        ident = (x, fx) -> (x, fx)
        if fa == 0
            return drive("Bisección", p, rule, ident, [a], [fa], ev)
        elseif fb == 0
            return drive("Bisección", p, rule, ident, [b], [fb], ev)
        end
        c = a + (b - a) / 2
        fc = F(c)
        if sign(fa) == sign(fb)
            nobracket = (x, fx) -> throw(BreakdownError(:no_bracket))
            return drive("Bisección", p, rule, nobracket, [c], [fc], ev)
        end
        ar = Ref(a)
        far = Ref(fa)
        br = Ref(b)
        step = function (x, fx)
            if sign(fx) == sign(far[])
                ar[] = x
                far[] = fx
            else
                br[] = x
            end
            xn = ar[] + (br[] - ar[]) / 2
            return xn, F(xn)
        end
        return drive("Bisección", p, rule, step, [c], [fc], ev)
    end
end

# ╔═╡ 302e1d7e-9cb1-5160-903f-c17d066a618c
begin
    """
        solve_newton(p, x0; rule)

    Newton–Raphson ``x_{n+1} = x_n - f(x_n)/f'(x_n)`` con derivada analítica. Lanza `BreakdownError(:zero_derivative)`
    si ``f'(x_n)`` es cero o no finita.
    """
    function solve_newton(p::Problem{T}, x0; rule::StopRule = StopRule(), kw...) where {T<:AbstractFloat}
        ev = Evals()
        F(x) = (ev.nf += 1; p.f(x))
        dF(x) = (ev.ndf += 1; p.df(x))
        step = function (x, fx)
            d = dF(x)
            (d == 0 || !isfinite(d)) && throw(BreakdownError(:zero_derivative))
            xn = x - fx / d
            return xn, F(xn)
        end
        x = T(x0)
        return drive("Newton", p, rule, step, [x], [F(x)], ev)
    end

    """
        solve_newton_fd(p, x0, scheme; rule)

    Newton con derivada **aproximada** por diferencias finitas (`:forward`: ``h=\\sqrt{\\varepsilon}\\,\\max(|x|,1)``, 1 evaluación extra de `f`;
    `:central`: ``h=\\varepsilon^{1/3}\\max(|x|,1)``, 2 evaluaciones extra). El paso efectivo se toma como `(x+h)-x`.
    """
    function solve_newton_fd(p::Problem{T}, x0, scheme::Symbol; rule::StopRule = StopRule(), kw...) where {T<:AbstractFloat}
        (scheme === :forward || scheme === :central) || throw(ArgumentError("esquema desconocido: $scheme"))
        ev = Evals()
        F(x) = (ev.nf += 1; p.f(x))
        third = one(T) / 3
        step = function (x, fx)
            if scheme === :forward
                xh = x + sqrt(eps(T)) * max(abs(x), one(T))
                d = (F(xh) - fx) / (xh - x)
            else
                h0 = eps(T)^third * max(abs(x), one(T))
                xp = x + h0
                xm = x - h0
                d = (F(xp) - F(xm)) / (xp - xm)
            end
            (d == 0 || !isfinite(d)) && throw(BreakdownError(:zero_derivative))
            xn = x - fx / d
            return xn, F(xn)
        end
        x = T(x0)
        label = scheme === :forward ? "Newton (dif. finitas adelante)" : "Newton (dif. finitas centrales)"
        return drive(label, p, rule, step, [x], [F(x)], ev)
    end
end

# ╔═╡ 193c78d7-9284-5792-b456-47cdfc832307
begin
    """
        solve_secant(p, x0; x1=nothing, rule)

    Secante ``x_{n+1} = x_n - f(x_n)(x_n-x_{n-1})/(f(x_n)-f(x_{n-1}))``. Si no se da `x1`, se toma
    ``x_1 = x_0 + 0.01\\max(|x_0|,1)``. Las dos primeras evaluaciones de `f` se cuentan.
    """
    function solve_secant(p::Problem{T}, x0; x1 = nothing, rule::StopRule = StopRule(), kw...) where {T<:AbstractFloat}
        ev = Evals()
        F(x) = (ev.nf += 1; p.f(x))
        xa = T(x0)
        xb = x1 === nothing ? xa + (T(1) / 100) * max(abs(xa), one(T)) : T(x1)
        fa = F(xa)
        fb = F(xb)
        xp = Ref(xa)
        fp = Ref(fa)
        step = function (x, fx)
            den = fx - fp[]
            den == 0 && throw(BreakdownError(:zero_denominator))
            xn = x - fx * ((x - xp[]) / den)
            xp[] = x
            fp[] = fx
            return xn, F(xn)
        end
        return drive("Secante", p, rule, step, [xa, xb], [fa, fb], ev)
    end

    """
        solve_fixed_point(p, x0, form; rule)

    Iteración ``x_{n+1} = g(x_n)`` con la `form`-ésima reformulación de `p.forms`. Cada evaluación de `g` se cuenta en `ng`;
    el residuo de diagnóstico ``f(x_n)`` **no** se cuenta.
    """
    function solve_fixed_point(p::Problem{T}, x0, form::Int; rule::StopRule = StopRule(), kw...) where {T<:AbstractFloat}
        1 <= form <= length(p.forms) || throw(ArgumentError("forma de punto fijo inexistente: $form"))
        g = p.forms[form][2]
        ev = Evals()
        G(x) = (ev.ng += 1; g(x))
        step = function (x, fx)
            xn = G(x)
            return xn, p.f(xn)
        end
        x = T(x0)
        return drive("Punto fijo", p, rule, step, [x], [p.f(x)], ev)
    end
end

# ╔═╡ 969e7efc-f0f4-507d-9d4a-ddecf39195a5
begin
    """
        solve_halley(p, x0; rule)

    Halley en la forma estable ``u=f/f'``, ``x_{n+1}=x_n-u/(1-u f''/(2f'))``. Falla si ``f'=0`` o si el denominador se anula.
    """
    function solve_halley(p::Problem{T}, x0; rule::StopRule = StopRule(), kw...) where {T<:AbstractFloat}
        ev = Evals()
        F(x) = (ev.nf += 1; p.f(x))
        dF(x) = (ev.ndf += 1; p.df(x))
        d2F(x) = (ev.nd2f += 1; p.d2f(x))
        step = function (x, fx)
            d = dF(x)
            d2 = d2F(x)
            (d == 0 || !isfinite(d)) && throw(BreakdownError(:zero_derivative))
            u = fx / d
            den = one(T) - u * d2 / (2d)
            den == 0 && throw(BreakdownError(:zero_denominator))
            xn = x - u / den
            return xn, F(xn)
        end
        x = T(x0)
        return drive("Halley", p, rule, step, [x], [F(x)], ev)
    end

    """
        solve_steffensen(p, x0, g; rule)

    Steffensen con paso ``h_n=g(f(x_n))``: ``\\Gamma_n=(f(x_n+h_n)-f(x_n))/h_n``, ``x_{n+1}=x_n-f(x_n)/\\Gamma_n``.
    `g = :identity` es el método clásico; `:tanh` y `:clip` (``\\mathrm{clamp}(v,-1,1)``) son las variantes acotadas de
    Wagemakers y Periwal (2025). El paso efectivo `(x+h)-x` se usa en el cociente. Cuesta 2 evaluaciones de `f` por iteración.
    Falla si `x+h == x` (cancelación total) o si `f(x+h) == f(x)`.
    """
    function solve_steffensen(p::Problem{T}, x0, g::Symbol; rule::StopRule = StopRule(), kw...) where {T<:AbstractFloat}
        gfun = if g === :identity
            v -> v
        elseif g === :tanh
            v -> tanh(v)
        elseif g === :clip
            v -> clamp(v, -one(T), one(T))
        else
            throw(ArgumentError("función g desconocida: $g"))
        end
        ev = Evals()
        F(x) = (ev.nf += 1; p.f(x))
        step = function (x, fx)
            xh = x + gfun(fx)
            xh == x && throw(BreakdownError(:increment_lost))
            den = F(xh) - fx
            den == 0 && throw(BreakdownError(:zero_denominator))
            gam = den / (xh - x)
            xn = x - fx / gam
            return xn, F(xn)
        end
        x = T(x0)
        label = g === :identity ? "Steffensen" : "Steffensen ($(g))"
        return drive(label, p, rule, step, [x], [F(x)], ev)
    end
end

# ╔═╡ 35f0dc42-7107-5d02-b8ac-fc29cf1d481b
begin
    """
        solve_shamanskii(p, x0, steps; rule)

    Un ciclo externo calcula ``d=f'(x_k)`` **una vez** y hace `steps` pasos internos ``y\\leftarrow y-f(y)/d``.
    El iterado registrado es el de fin de ciclo. `steps=1` es Newton. Costo por ciclo: 1 `f'` y `steps` evaluaciones de `f`.
    """
    function solve_shamanskii(p::Problem{T}, x0, steps::Int; rule::StopRule = StopRule(), kw...) where {T<:AbstractFloat}
        steps >= 1 || throw(ArgumentError("m debe ser ≥ 1"))
        ev = Evals()
        F(x) = (ev.nf += 1; p.f(x))
        dF(x) = (ev.ndf += 1; p.df(x))
        step = function (x, fx)
            d = dF(x)
            (d == 0 || !isfinite(d)) && throw(BreakdownError(:zero_derivative))
            y = x
            fy = fx
            for _ in 1:steps
                y = y - fy / d
                fy = F(y)
                (fy == 0 || !isfinite(fy)) && break
            end
            return y, fy
        end
        x = T(x0)
        return drive("Shamanskii (m=$(steps))", p, rule, step, [x], [F(x)], ev)
    end
end

# ╔═╡ bd6a4915-dff7-595f-b964-6fc30193019e
begin
    """
        solve_modified_newton(p, x0, mult; rule)

    Newton modificado ``x_{n+1}=x_n-m\\,f(x_n)/f'(x_n)`` con multiplicidad conocida `mult`.
    """
    function solve_modified_newton(p::Problem{T}, x0, mult::Int; rule::StopRule = StopRule(), kw...) where {T<:AbstractFloat}
        ev = Evals()
        F(x) = (ev.nf += 1; p.f(x))
        dF(x) = (ev.ndf += 1; p.df(x))
        mT = T(mult)
        step = function (x, fx)
            d = dF(x)
            (d == 0 || !isfinite(d)) && throw(BreakdownError(:zero_derivative))
            xn = x - mT * fx / d
            return xn, F(xn)
        end
        x = T(x0)
        return drive("Newton modificado (m=$(mult))", p, rule, step, [x], [F(x)], ev)
    end

    """
        solve_schroeder(p, x0; rule)

    Newton aplicado a ``u=f/f'`` (raíz simple aunque ``f`` tenga una múltiple): ``x_{n+1}=x_n-f f'/(f'^2-f f'')``.
    No necesita conocer la multiplicidad pero usa `f''`.
    """
    function solve_schroeder(p::Problem{T}, x0; rule::StopRule = StopRule(), kw...) where {T<:AbstractFloat}
        ev = Evals()
        F(x) = (ev.nf += 1; p.f(x))
        dF(x) = (ev.ndf += 1; p.df(x))
        d2F(x) = (ev.nd2f += 1; p.d2f(x))
        step = function (x, fx)
            d = dF(x)
            d2 = d2F(x)
            den = d * d - fx * d2
            den == 0 && throw(BreakdownError(:zero_denominator))
            xn = x - fx * d / den
            return xn, F(xn)
        end
        x = T(x0)
        return drive("Newton–Schröder", p, rule, step, [x], [F(x)], ev)
    end
end

# ╔═╡ 87b74a32-9ee1-5623-91f1-fcccc7846eef
md"""
## III.4 Despachador, catálogo de métodos y utilidades de selección
"""

# ╔═╡ dde068ba-21db-5abf-9a11-1b7fc1dd58a6
begin
    abstract type RootMethod end
    struct Bisection <: RootMethod end
    struct Newton <: RootMethod end
    struct NewtonFD <: RootMethod
        scheme::Symbol
    end
    struct Secant <: RootMethod end
    struct FixedPoint <: RootMethod
        form::Int
    end
    struct Halley <: RootMethod end
    struct Steffensen <: RootMethod
        g::Symbol
    end
    struct Shamanskii <: RootMethod
        steps::Int
    end
    struct ModifiedNewton <: RootMethod
        mult::Int
    end
    struct SchroederNewton <: RootMethod end

    solve(::Bisection, p, x0; kw...) = solve_bisection(p, x0; kw...)
    solve(::Newton, p, x0; kw...) = solve_newton(p, x0; kw...)
    solve(m::NewtonFD, p, x0; kw...) = solve_newton_fd(p, x0, m.scheme; kw...)
    solve(::Secant, p, x0; kw...) = solve_secant(p, x0; kw...)
    solve(m::FixedPoint, p, x0; kw...) = solve_fixed_point(p, x0, m.form; kw...)
    solve(::Halley, p, x0; kw...) = solve_halley(p, x0; kw...)
    solve(m::Steffensen, p, x0; kw...) = solve_steffensen(p, x0, m.g; kw...)
    solve(m::Shamanskii, p, x0; kw...) = solve_shamanskii(p, x0, m.steps; kw...)
    solve(m::ModifiedNewton, p, x0; kw...) = solve_modified_newton(p, x0, m.mult; kw...)
    solve(::SchroederNewton, p, x0; kw...) = solve_schroeder(p, x0; kw...)

    method_label(::Bisection) = "Bisección"
    method_label(::Newton) = "Newton"
    method_label(m::NewtonFD) = m.scheme === :forward ? "Newton (dif. finitas adelante)" : "Newton (dif. finitas centrales)"
    method_label(::Secant) = "Secante"
    method_label(::FixedPoint) = "Punto fijo"
    method_label(::Halley) = "Halley"
    method_label(m::Steffensen) = m.g === :identity ? "Steffensen" : "Steffensen ($(m.g))"
    method_label(m::Shamanskii) = "Shamanskii (m=$(m.steps))"
    method_label(m::ModifiedNewton) = "Newton modificado (m=$(m.mult))"
    method_label(::SchroederNewton) = "Newton–Schröder"

    theory_order(::Bisection) = 1.0
    theory_order(::FixedPoint) = 1.0
    theory_order(::Newton) = 2.0
    theory_order(::NewtonFD) = 2.0
    theory_order(::Secant) = (1 + sqrt(5.0)) / 2
    theory_order(::Halley) = 3.0
    theory_order(::Steffensen) = 2.0
    theory_order(m::Shamanskii) = Float64(m.steps + 1)
    theory_order(::ModifiedNewton) = 2.0
    theory_order(::SchroederNewton) = 2.0

    const METHOD_OPTIONS = [
        "bisection" => "Bisección",
        "newton" => "Newton",
        "secant" => "Secante",
        "fixed" => "Punto fijo",
        "halley" => "Halley",
        "steffensen" => "Steffensen",
        "shamanskii" => "Shamanskii (m)",
        "newton_fd" => "Newton (dif. finitas adelante)",
        "newton_fdc" => "Newton (dif. finitas centrales)",
        "steffensen_tanh" => "Steffensen estabilizado (tanh)",
        "steffensen_clip" => "Steffensen estabilizado (clip)",
        "modnewton" => "Newton modificado",
        "schroeder" => "Newton–Schröder",
    ]

    "Construye un método a partir de su clave (los parámetros `steps`, `mult`, `form` solo se usan donde corresponde)."
    function make_method(key::String; steps::Int = 2, mult::Int = 1, form::Int = 1)
        key == "bisection" && return Bisection()
        key == "newton" && return Newton()
        key == "secant" && return Secant()
        key == "fixed" && return FixedPoint(form)
        key == "halley" && return Halley()
        key == "steffensen" && return Steffensen(:identity)
        key == "steffensen_tanh" && return Steffensen(:tanh)
        key == "steffensen_clip" && return Steffensen(:clip)
        key == "shamanskii" && return Shamanskii(steps)
        key == "newton_fd" && return NewtonFD(:forward)
        key == "newton_fdc" && return NewtonFD(:central)
        key == "modnewton" && return ModifiedNewton(mult)
        key == "schroeder" && return SchroederNewton()
        throw(ArgumentError("método desconocido: $key"))
    end
end

# ╔═╡ d2ab445a-81a6-50ff-8905-d778bd20c209
md"""
## III.5 Utilidades de análisis: orden observado, constantes y tablas

El **orden observado** se calcula con la fórmula de la Sección V. Una terna ``(e_{n-1},e_n,e_{n+1})`` se **descarta** si algún error es cero, no finito, está por debajo del *suelo de redondeo*
``50\,\varepsilon\,\lvert r\rvert`` (donde el ruido de punto flotante domina), o si ``\log(e_n/e_{n-1})\approx0`` (estacionario, denominador casi nulo).
"""

# ╔═╡ 74149064-8479-5258-9897-aa946e1be673
begin
    """
        observed_order(err; floor=0.0)

    ``p_n=\\log(e_{n+1}/e_n)/\\log(e_n/e_{n-1})`` centrado en cada posición `k` (error `k-1`, `k`, `k+1`);
    devuelve `NaN` donde la terna no es válida (ceros, no finitos, por debajo de `floor` o denominador casi nulo).
    """
    function observed_order(err::AbstractVector{<:Real}; floor::Float64 = 0.0)
        n = length(err)
        p = fill(NaN, n)
        for k in 2:n-1
            e0, e1, e2 = err[k-1], err[k], err[k+1]
            ok = all(e -> isfinite(e) && e > 0 && e > floor, (e0, e1, e2))
            ok || continue
            l1 = log(e1 / e0)
            abs(l1) < 1e-8 && continue
            p[k] = log(e2 / e1) / l1
        end
        return p
    end

    "Resumen del orden observado: último valor válido y mediana de los últimos `nlast` valores válidos."
    function order_summary(res::SolveResult; nlast::Int = 3)
        floor = 50 * res.eps * res.rabs
        p = observed_order(res.err; floor = floor)
        valid = findall(!isnan, p)
        isempty(valid) && return (p_last = NaN, p_med = NaN, p = p)
        sel = valid[max(1, end - nlast + 1):end]
        return (p_last = p[valid[end]], p_med = median(p[sel]), p = p)
    end

    "Constante asintótica observada ``e_{n+1}/e_n^{p}`` en el último índice con ambos errores sobre el suelo de redondeo."
    function observed_constant(res::SolveResult, porder::Float64)
        floor = 50 * res.eps * res.rabs
        e = res.err
        for n in length(e)-1:-1:1
            if isfinite(e[n]) && isfinite(e[n+1]) && e[n] > floor && e[n+1] > floor
                return exp(log(e[n+1]) - porder * log(e[n]))
            end
        end
        return NaN
    end

    "Factor geométrico medio por iteración sobre los últimos `window` pasos con error sobre el suelo (para convergencia lineal)."
    function linear_factor(res::SolveResult; window::Int = 8)
        floor = 50 * res.eps * res.rabs
        e = res.err
        idx = findall(v -> isfinite(v) && v > 0 && v > floor, e)
        length(idx) < 2 && return NaN
        idx = idx[max(1, end - window):end]
        i0, i1 = idx[1], idx[end]
        return (e[i1] / e[i0])^(1 / (i1 - i0))
    end

    "Constante asintótica **teórica** (Sección II) evaluada en la raíz de referencia; `NaN` si no hay fórmula."
    function theory_constant(m::RootMethod, p::Problem)
        r = p.rref
        d1 = p.df(r)
        d2 = p.d2f(r)
        d3 = p.d3f(r)
        a2 = d2 / (2d1)
        a3 = d3 / (6d1)
        val = if m isa Newton || m isa NewtonFD
            abs(a2)
        elseif m isa Halley
            abs(a2^2 - a3)
        elseif m isa Steffensen
            abs(a2 * (1 + d1))
        elseif m isa Secant
            abs(a2)^((sqrt(BigFloat(5)) - 1) / 2)
        elseif m isa Shamanskii
            BigFloat(2)^(m.steps - 1) * abs(a2)^m.steps
        elseif m isa Bisection
            BigFloat(1) / 2
        elseif m isa FixedPoint
            g = p.forms[m.form][2]
            h = BigFloat(10)^(-30)
            abs((g(r + h) - g(r - h)) / (2h))
        else
            NaN
        end
        return Float64(val)
    end

    "Factor lineal teórico por ciclo de Shamanskii para ``f=(x-r)^k``: ``a_{j+1}=a_j-a_j^k/k``, ``a_0=1``, tras `m` pasos."
    function shamanskii_linear_factor(k::Int, m::Int)
        a = 1.0
        for _ in 1:m
            a = a - a^k / k
        end
        return a
    end

    "Costo total ponderado: `nf + w1*ndf + w2*nd2f + ng` (la evaluación de `g` cuenta como una de `f`)."
    function total_cost(res::SolveResult; w1::Real = 1.0, w2::Real = 1.0)
        h = res.hist[end]
        return h[1] + w1 * h[2] + w2 * h[3] + h[4]
    end

    "Costo acumulado ponderado en cada iterado."
    cum_cost(res::SolveResult; w1::Real = 1.0, w2::Real = 1.0) = [h[1] + w1 * h[2] + w2 * h[3] + h[4] for h in res.hist]
end

# ╔═╡ 19bd76b2-ef70-5b30-b704-252f65985c3a
begin
    DataFrame([(k = k,
                Newton = (k - 1) / k,
                Steffensen = (k - 1) / k,
                Halley = (k - 1) / (k + 1),
                Shamanskii_m2 = shamanskii_linear_factor(k, 2),
                Shamanskii_m3 = shamanskii_linear_factor(k, 3),
                Shamanskii_m5 = shamanskii_linear_factor(k, 5)) for k in 2:6])
end

# ╔═╡ 90f35680-e755-5ae7-ba74-c32319f1e433
begin
    "Tabla de iteraciones de una ejecución (``n``, ``x_n`` con 25 cifras, ``f(x_n)``, error, razón de errores y orden observado)."
    function iteration_table(res::SolveResult; with_order::Bool = true)
        n = length(res.x)
        e = res.err
        ratio = [(k == 1 || !(e[k-1] > 0) || !isfinite(e[k-1])) ? NaN : e[k] / e[k-1] for k in 1:n]
        df = DataFrame(n = collect(0:n-1), x = [fmt(x; sig = 25) for x in res.x],
                       fx = [Float64(v) for v in res.fx], error_abs = copy(e), razon_e = ratio)
        if with_order
            df.orden_obs = order_summary(res).p
        end
        return df
    end

    "Tabla comparativa de varias ejecuciones (estado, iteraciones, evaluaciones, errores y residuo finales)."
    function results_table(results)
        rows = [(metodo = r.method, tipo = r.tname, estado = String(r.status), causa = String(r.reason),
                 iter = r.iters, nf = r.hist[end][1], ndf = r.hist[end][2], nd2f = r.hist[end][3], ng = r.hist[end][4],
                 x_final = fmt(r.x[end]; sig = 20), error_abs = r.err[end], error_rel = r.err[end] / r.rabs,
                 residuo = Float64(abs(r.fx[end]))) for r in results]
        return DataFrame(rows)
    end

    const PLOT_COLORS = [:royalblue, :crimson, :seagreen, :darkorange, :purple, :teal, :goldenrod, :darkgray, :black, :magenta, :brown, :navy]
    plot_color(i::Int) = PLOT_COLORS[mod1(i, length(PLOT_COLORS))]

    "Error absoluto frente a la iteración (escala logarítmica). Los errores nulos se omiten."
    function plot_error_history(results; title::String = "")
        isempty(results) && return plot(; title = "Seleccione al menos un método")
        plt = plot(; yscale = :log10, xlabel = "iteración n", ylabel = "error absoluto |xₙ − r|", title = title)
        for (i, r) in enumerate(results)
            e = logsafe(r.err)
            plot!(plt, collect(0:length(e)-1), e; label = r.method, marker = :circle, markersize = 3, color = plot_color(i))
        end
        return plt
    end

    "Orden observado ``p_n`` (línea con marcadores) frente a la iteración, con el orden teórico como línea discontinua."
    function plot_orders(results, methods; ylim = (0.0, 5.0), title::String = "")
        plt = plot(; xlabel = "iteración n", ylabel = "orden observado pₙ", ylims = ylim, title = title)
        for (i, (r, m)) in enumerate(zip(results, methods))
            m isa Bisection && continue
            s = order_summary(r)
            plot!(plt, collect(0:length(s.p)-1), s.p; label = r.method, marker = :circle, markersize = 3, color = plot_color(i))
            hline!(plt, [theory_order(m)]; color = plot_color(i), linestyle = :dash, label = "")
        end
        return plt
    end

    "Elige el dato inicial: el texto del usuario si es numérico; si no, el valor por defecto del problema (distinto para punto fijo)."
    function pick_x0(spec, m::RootMethod, txt::AbstractString)
        v = tryparse(Float64, strip(txt))
        v !== nothing && return v
        return m isa FixedPoint ? spec.fp_x0 : spec.x0
    end
end

# ╔═╡ ee44c745-ac18-5f39-91d6-91d0be257636
md"""
## Preguntas de reflexión — Sección III

1. ¿Por qué se elige ``x_{n+1}=x_n`` o ``x_{n+1}=x_{n-1}`` como señal de estancamiento? ¿Qué ciclos más largos podrían escaparse?
2. ¿Qué cambiaría en el conteo de evaluaciones si Newton evaluara `f` dos veces (una para el paso y otra para el residuo)?
3. El residuo diagnóstico de punto fijo no se cuenta. ¿Es justo para comparar con Newton? Discútalo.
4. ¿Por qué el paso efectivo `(x+h)-x` mejora la diferencia dividida cuando ``h`` es pequeño comparado con ``x``?
"""

# ╔═╡ e316b869-0bfd-5ad1-a0c9-45593e263ff1
md"""
# Sección IV. Funciones de prueba

Cada función se construye con `build_fk(T)`, que devuelve `f`, `f'`, `f''`, `f'''` (analíticas) y las **reformulaciones de punto fijo**. Las derivadas analíticas son exactas salvo redondeo; en
la Sección VIII se contrasta su costo con el de una derivada aproximada (`Newton (dif. finitas)`). Las constantes que no son enteros pequeños se crean con `const_in(T, num, den)`, que redondea **una sola vez y correctamente** al tipo `T`.
"""

# ╔═╡ ea368e36-ec47-5257-852c-eface3500f1b
begin
    "Constante racional `num/den` correctamente redondeada a `T` (vía `BigFloat`): evita literales `Float64` que contaminarían `Float32`."
    const_in(::Type{T}, num::Integer, den::Integer) where {T<:AbstractFloat} = T(BigFloat(num) / BigFloat(den))

    "Reformulación de punto fijo por relajación: ``g(x)=x-\\lambda f(x)``."
    relaxed(f, lam) = x -> x - lam * f(x)

    function build_f1(::Type{T}) where {T<:AbstractFloat}
        f(x) = x^2 - 2
        df(x) = 2x
        d2f(x) = oftype(x, 2)
        d3f(x) = zero(x)
        forms = Tuple{String,Function}[
            ("g(x) = x − f(x)/4", relaxed(f, T(1) / 4)),
            ("g(x) = 2/x (ciclo de período 2)", x -> 2 / x),
        ]
        return (f = f, df = df, d2f = d2f, d3f = d3f, forms = forms)
    end

    function build_f2(::Type{T}) where {T<:AbstractFloat}
        f(x) = x^3 - x - 2
        df(x) = 3x^2 - 1
        d2f(x) = 6x
        d3f(x) = oftype(x, 6)
        forms = Tuple{String,Function}[
            ("g(x) = x − f(x)/8", relaxed(f, T(1) / 8)),
            ("g(x) = x³ − 2 (repulsor: g′(r) ≈ 6,9)", x -> x^3 - 2),
        ]
        return (f = f, df = df, d2f = d2f, d3f = d3f, forms = forms)
    end

    function build_f3(::Type{T}) where {T<:AbstractFloat}
        f(x) = cos(x) - x
        df(x) = -sin(x) - 1
        d2f(x) = -cos(x)
        d3f(x) = sin(x)
        forms = Tuple{String,Function}[
            ("g(x) = cos x  (g′(r) = −sin r ≈ −0,674)", x -> cos(x)),
            ("g(x) = arccos x (repulsor; sale del dominio)", x -> acos(x)),
        ]
        return (f = f, df = df, d2f = d2f, d3f = d3f, forms = forms)
    end

    function build_f4(::Type{T}) where {T<:AbstractFloat}
        f(x) = (x - 1)^3
        df(x) = 3 * (x - 1)^2
        d2f(x) = 6 * (x - 1)
        d3f(x) = oftype(x, 6)
        forms = Tuple{String,Function}[
            ("g(x) = x − f(x)/2 (sublineal: g′(r) = 1)", relaxed(f, T(1) / 2)),
            ("g(x) = x − f(x)", relaxed(f, T(1))),
        ]
        return (f = f, df = df, d2f = d2f, d3f = d3f, forms = forms)
    end

    function build_f5(::Type{T}) where {T<:AbstractFloat}
        f(x) = exp(x) - 10
        df(x) = exp(x)
        d2f(x) = exp(x)
        d3f(x) = exp(x)
        forms = Tuple{String,Function}[
            ("g(x) = x − f(x)/20", relaxed(f, T(1) / 20)),
            ("g(x) = x − f(x)/2 (|g′(r)| = 4: repulsor)", relaxed(f, T(1) / 2)),
        ]
        return (f = f, df = df, d2f = d2f, d3f = d3f, forms = forms)
    end

    function build_f6(::Type{T}) where {T<:AbstractFloat}
        c = const_in(T, 1, 10^16)
        f(x) = x^2 - c
        df(x) = 2x
        d2f(x) = oftype(x, 2)
        d3f(x) = zero(x)
        forms = Tuple{String,Function}[
            ("g(x) = x − 2,5·10⁷ f(x)  (cuenca minúscula)", relaxed(f, const_in(T, 25_000_000, 1))),
            ("g(x) = x − f(x)  (razón ≈ 1 − 2·10⁻⁸)", relaxed(f, T(1))),
        ]
        return (f = f, df = df, d2f = d2f, d3f = d3f, forms = forms)
    end

    "Variante: ``(x-1)^3`` **desarrollado** (``x^3-3x^2+3x-1``): misma función, evaluación con cancelación."
    function build_f4exp(::Type{T}) where {T<:AbstractFloat}
        f(x) = x^3 - 3x^2 + 3x - 1
        df(x) = 3x^2 - 6x + 3
        d2f(x) = 6x - 6
        d3f(x) = oftype(x, 6)
        forms = Tuple{String,Function}[("g(x) = x − f(x)/2", relaxed(f, T(1) / 2))]
        return (f = f, df = df, d2f = d2f, d3f = d3f, forms = forms)
    end

    "Variante: ``(x-1)^3(x+2)=x^4-x^3-3x^2+5x-2``: raíz triple en 1 y raíz simple en −2."
    function build_f4b(::Type{T}) where {T<:AbstractFloat}
        f(x) = (x - 1)^3 * (x + 2)
        df(x) = (x - 1)^2 * (4x + 5)
        d2f(x) = (x - 1) * (12x + 6)
        d3f(x) = 24x - 6
        forms = Tuple{String,Function}[("g(x) = x − f(x)/4", relaxed(f, T(1) / 4))]
        return (f = f, df = df, d2f = d2f, d3f = d3f, forms = forms)
    end

    "Familia ``(x-1)^k`` (multiplicidad `k`), usada en el Experimento 5."
    function build_power(k::Int)
        function builder(::Type{T}) where {T<:AbstractFloat}
            f(x) = (x - 1)^k
            df(x) = k * (x - 1)^(k - 1)
            d2f(x) = k * (k - 1) * (x - 1)^(k - 2)
            d3f(x) = k >= 3 ? k * (k - 1) * (k - 2) * (x - 1)^(k - 3) : zero(x)
            forms = Tuple{String,Function}[("g(x) = x − f(x)/2", relaxed(f, T(1) / 2))]
            return (f = f, df = df, d2f = d2f, d3f = d3f, forms = forms)
        end
        return builder
    end
end

# ╔═╡ 1f5a20b6-6fb9-5e76-9e42-85c1c92cef5f
md"""
## IV.1 Catálogo: fenómeno, raíces, datos iniciales y limitaciones
"""

# ╔═╡ 230f7a84-7970-5c01-baae-18a781d7b331
begin
    "Raíz de referencia por Newton en `BigFloat` (se usa solo para construir la referencia; se verifica con el residuo)."
    function newton_reference(f, df, x0::Real; iters::Int = 60)
        x = BigFloat(x0)
        for _ in 1:iters
            x -= f(x) / df(x)
        end
        return x
    end

    "Especificación de un problema: funciones, raíz de referencia, raíces conocidas, datos iniciales y metadatos."
    struct ProblemSpec
        key::Symbol
        name::String
        expr::String
        build::Function
        rootfun::Function
        roots::Vector{Float64}
        x0::Float64
        fp_x0::Float64
        bracket::Tuple{Float64,Float64}
        domain::Tuple{Float64,Float64}
        mult::Int
        note::String
    end

    const SPEC_ORDER = ["f1", "f2", "f3", "f4", "f5", "f6", "f4b", "f4exp"]

    const SPECS = Dict{String,ProblemSpec}(
        "f1" => ProblemSpec(:f1, "f₁", "x² − 2", build_f1, () -> sqrt(BigFloat(2)),
            [sqrt(2.0), -sqrt(2.0)], 1.0, 1.0, (1.0, 2.0), (-3.0, 3.0), 1,
            "Caso ideal: raíz simple con forma cerrada (√2). Newton es el método de Herón. Fenómeno: órdenes teóricos limpios y suelo de redondeo; residuo ≈ ε incluso en el mejor flotante."),
        "f2" => ProblemSpec(:f2, "f₂", "x³ − x − 2", build_f2,
            () -> (b = build_f2(BigFloat); newton_reference(b.f, b.df, 1.5)),
            [1.5213797068045676], 2.0, 1.5, (1.0, 2.0), (-3.0, 3.0), 1,
            "Cúbica con una sola raíz real (las otras dos son complejas). Tiene extremos locales en ±1/√3 donde f′=0: sensibilidad al dato inicial de Newton y Halley."),
        "f3" => ProblemSpec(:f3, "f₃", "cos x − x", build_f3,
            () -> (b = build_f3(BigFloat); newton_reference(b.f, b.df, 0.7390851332151607)),
            [0.7390851332151607], 1.0, 1.0, (0.0, 1.0), (-6.0, 6.0), 1,
            "Trascendente sin forma cerrada. f′ = −sin x − 1 se anula en −π/2 + 2πk: Newton salta lejos. El punto fijo natural x = cos x converge linealmente con razón |sin r| ≈ 0,674."),
        "f4" => ProblemSpec(:f4, "f₄", "(x − 1)³", build_f4, () -> BigFloat(1),
            [1.0], 2.0, 2.0, (0.0, 3.0), (-1.0, 3.0), 3,
            "Raíz triple: f = f′ = f″ = 0 en r. Newton y Steffensen degradan a convergencia lineal (factor 2/3), Halley a 1/2, punto fijo es sublineal. Forma factorizada: sin cancelación."),
        "f5" => ProblemSpec(:f5, "f₅", "eˣ − 10", build_f5, () -> log(BigFloat(10)),
            [log(10.0)], 3.0, 3.0, (0.0, 5.0), (-4.0, 6.0), 1,
            "Creciente y convexa: Newton converge en teoría desde cualquier x₀ (Teorema 3.2.2 de Kincaid y Cheney). En la práctica, x₀ ≪ 0 provoca un salto enorme y desbordamiento en Float64/Float32; x₀ ≫ 0 avanza solo 1 unidad por iteración."),
        "f6" => ProblemSpec(:f6, "f₆", "x² − 10⁻¹⁶", build_f6, () -> inv(BigFloat(10)^8),
            [1.0e-8, -1.0e-8], 1.0, 1.5e-8, (0.0, 1.0), (-2.0, 2.0), 1,
            "Raíces ±10⁻⁸ muy pequeñas: las tolerancias absolutas son engañosas (|f|<10⁻¹² se cumple con |x|<10⁻⁶, error 100×). Newton necesita ~27 iteraciones de 'media por paso' antes del régimen cuadrático."),
        "f4b" => ProblemSpec(:f4b, "f₄ᵇ", "(x − 1)³(x + 2)", build_f4b, () -> BigFloat(1),
            [1.0], 1.5, 1.5, (0.0, 3.0), (-3.0, 3.0), 3,
            "Raíz triple genérica (la otra raíz, −2, es simple). Permite ver que Newton modificado y Newton–Schröder recuperan el orden 2 sin el artefacto de la potencia pura."),
        "f4exp" => ProblemSpec(:f4exp, "f₄ᵉˣᵖ", "x³ − 3x² + 3x − 1", build_f4exp, () -> BigFloat(1),
            [1.0], 2.0, 2.0, (0.0, 3.0), (-1.0, 3.0), 3,
            "El mismo (x − 1)³ pero desarrollado: la evaluación cerca de x = 1 sufre cancelación catastrófica; el error alcanzable es ~ε^(1/3)."),
    )

    const SPEC_OPTIONS = [
        "f1" => "f₁(x) = x² − 2",
        "f2" => "f₂(x) = x³ − x − 2",
        "f3" => "f₃(x) = cos x − x",
        "f4" => "f₄(x) = (x − 1)³",
        "f5" => "f₅(x) = eˣ − 10",
        "f6" => "f₆(x) = x² − 10⁻¹⁶",
        "f4b" => "f₄ᵇ(x) = (x − 1)³(x + 2)",
        "f4exp" => "f₄ᵉˣᵖ(x) = x³ − 3x² + 3x − 1",
    ]

    const TYPE_OPTIONS = ["f32" => "Float32", "f64" => "Float64", "big" => "BigFloat (100 dígitos)"]
    type_of(key::String) = key == "f32" ? Float32 : (key == "f64" ? Float64 : BigFloat)
end

# ╔═╡ 46f13bf9-1676-5fdd-a5d0-9abd73eb5d12
begin
    const ROOT_CACHE = Dict{Symbol,BigFloat}()

    "Raíz de referencia de 1200 bits (con caché por problema)."
    function get_ref_root(spec::ProblemSpec)
        return get!(ROOT_CACHE, spec.key) do
            setprecision(BigFloat, REFBITS) do
                spec.rootfun()
            end
        end
    end

    "Construye el `Problem{T}` (debe llamarse dentro de `with_precision` cuando `T == BigFloat`)."
    function make_problem(spec::ProblemSpec, ::Type{T}) where {T<:AbstractFloat}
        b = spec.build(T)
        rref = get_ref_root(spec)
        lo, hi = spec.bracket
        return Problem{T}(spec.key, b.f, b.df, b.d2f, b.d3f, b.forms, rref, Float64(abs(rref)), (T(lo), T(hi)), spec.mult)
    end

    "Especificación de la familia ``(x-1)^k``."
    function make_power_spec(k::Int)
        return ProblemSpec(Symbol("power", k), "(x−1)^$(k)", "(x − 1)^$(k)", build_power(k), () -> BigFloat(1),
            [1.0], 2.0, 1.5, (0.0, 3.0), (-1.0, 3.0), k, "Familia de potencias (multiplicidad $(k))")
    end

    """
        run_method(spec, método, T; x0, x1, bracket, rule, digits)

    Ejecuta un método sobre el problema `spec` con el tipo `T` (para `BigFloat`, con `digits` dígitos decimales).
    Si no se indica `x0`, usa el dato inicial por defecto del problema (distinto para punto fijo).
    """
    function run_method(spec::ProblemSpec, m::RootMethod, ::Type{T}; x0 = nothing, x1 = nothing, bracket = nothing,
                        rule::StopRule = StopRule(), digits::Int = 100) where {T<:AbstractFloat}
        x0v = x0 === nothing ? (m isa FixedPoint ? spec.fp_x0 : spec.x0) : x0
        return with_precision(T; digits = digits) do
            p = make_problem(spec, T)
            solve(m, p, x0v; x1 = x1, bracket = bracket, rule = rule)
        end
    end
end

# ╔═╡ cae0c5dc-e186-5879-9c51-2890510a20fb
begin
    ej_bis = run_method(SPECS["f1"], Bisection(), Float64; rule = StopRule(maxiter = 8, detect_stagnation = false))
    iteration_table(ej_bis; with_order = false)
end

# ╔═╡ 6462a29b-c25e-553a-86b6-34ecb6d647fa
begin
    ej_fp = run_method(SPECS["f3"], FixedPoint(1), Float64; x0 = 1.0, rule = StopRule(maxiter = 10, detect_stagnation = false))
    iteration_table(ej_fp; with_order = false)
end

# ╔═╡ ecb3b0fa-d252-5549-8798-394b8839e2a4
begin
    ej_newton = run_method(SPECS["f1"], Newton(), BigFloat; x0 = 1.0, rule = StopRule(maxiter = 7, detect_stagnation = false))
    iteration_table(ej_newton)
end

# ╔═╡ 8c0fb5df-cd52-53c8-b1ab-2028725d7cef
begin
    ej_sec = run_method(SPECS["f1"], Secant(), BigFloat; x0 = 1.0, rule = StopRule(maxiter = 9, detect_stagnation = false))
    iteration_table(ej_sec)
end

# ╔═╡ 5755d43b-18c1-525a-9b46-be6bc5d35f2e
begin
    ej_stef = run_method(SPECS["f1"], Steffensen(:identity), BigFloat; x0 = 1.0, rule = StopRule(maxiter = 8, detect_stagnation = false))
    iteration_table(ej_stef)
end

# ╔═╡ 3a8e7427-5617-5dd6-be37-afb2f020dc6f
begin
    ej_hal = run_method(SPECS["f1"], Halley(), BigFloat; x0 = 1.0, rule = StopRule(maxiter = 5, detect_stagnation = false))
    iteration_table(ej_hal)
end

# ╔═╡ cf3efad7-039e-5516-8eaa-a92f9f092c83
begin
    ej_sha = run_method(SPECS["f1"], Shamanskii(2), BigFloat; x0 = 1.0, rule = StopRule(maxiter = 5, detect_stagnation = false))
    iteration_table(ej_sha)
end

# ╔═╡ 0022236f-1e89-5128-b21a-1eb1e9c6a6b2
begin
    DataFrame([(funcion = SPECS[k].name, expresion = SPECS[k].expr,
                raices_reales = join([string(round(r; sigdigits = 8)) for r in SPECS[k].roots], " ; "),
                x0 = SPECS[k].x0, x0_punto_fijo = SPECS[k].fp_x0,
                corchete = string(SPECS[k].bracket), dominio_mapas = string(SPECS[k].domain),
                multiplicidad = SPECS[k].mult) for k in SPEC_ORDER])
end

# ╔═╡ 247d7c1e-f1d8-5f9d-bfd6-be72ffc083c0
md"""
### Descripción de cada función

* **``f_1(x)=x^2-2``** — raíz positiva ``\sqrt2`` (la negativa, ``-\sqrt2``, también es raíz). *Fenómeno:* referencia ideal; ``f_1(x)=x^2-2`` no tiene raíz múltiple. *Datos:* ``x_0=1``, corchete ``[1,2]``. *Limitaciones:* ``x_0=0`` anula ``f'``. Aunque ``f_1`` se evalúa sin error grande, el **residuo** mínimo en `Float64` es ``\approx4{,}4\times10^{-16}`` (ningún flotante la anula; véase la Sección VI).
* **``f_2(x)=x^3-x-2``** — una raíz real ``\approx1{,}5214``. Admite forma cerrada (Cardano) usada como verificación cruzada. *Fenómeno:* extremos locales donde Newton falla y fuerte dependencia del dato inicial. *Datos:* ``x_0=2``, ``[1,2]``.
* **``f_3(x)=\cos x-x``** — raíz ``0{,}7390851332151607\ldots`` (única). *Fenómeno:* funciones trascendentes sin solución cerrada; punto fijo natural ``g=\cos``. *Datos:* ``x_0=1``, ``[0,1]``. *Limitaciones:* ``f'(x)=-\sin x-1`` se anula en ``-\pi/2+2\pi k``.
* **``f_4(x)=(x-1)^3``** — raíz triple en 1. *Fenómeno:* pérdida del orden de convergencia y mal condicionamiento. *Datos:* ``x_0=2``, ``[0,3]`` (hay cambio de signo porque la multiplicidad es impar).
* **``f_5(x)=e^x-10``** — raíz ``\ln10\approx2{,}302585``. *Fenómeno:* desbordamiento y comportamiento asimétrico de Newton (teorema global frente a implementación). *Datos:* ``x_0=3``, ``[0,5]``.
* **``f_6(x)=x^2-10^{-16}``** — raíces ``\pm10^{-8}``. *Fenómeno:* escalas pequeñas, tolerancias absolutas frente a relativas, falsos positivos del criterio de residuo. *Datos:* ``x_0=1``, ``[0,1]``.
* **``f_4^{\exp}``** y **``f_4^{b}``** — variantes de apoyo descritas en la Sección I.

**Derivadas.** Las analíticas son exactas (hasta redondeo). La aproximación numérica (diferencias finitas) tiene error de truncamiento ``O(h)`` y de redondeo ``O(\varepsilon/h)``, y además cuesta evaluaciones adicionales de ``f``; se estudia en las Secciones VI y VIII.
"""

# ╔═╡ 73164103-90fd-5e6f-93a8-e115180e9e79
md"""
## IV.2 Raíces de referencia y verificación

Las raíces de referencia se calculan con 1200 bits. Para ``f_1, f_4, f_5, f_6`` (y variantes) hay forma cerrada; ``f_2`` y ``f_3`` se obtienen por Newton en alta precisión y se verifican con el residuo.
Para ``f_2`` se contrasta además con la fórmula de Cardano, ``r=\sqrt[3]{1+s}+\sqrt[3]{1-s}``, ``s=\sqrt{26/27}``.
"""

# ╔═╡ 29246b94-770d-587d-9b46-3aadc1daa0a4
begin
    let
        rows = setprecision(BigFloat, REFBITS) do
            [(funcion = SPECS[k].name, raiz_referencia = fmt(get_ref_root(SPECS[k]); sig = 45),
              residuo_en_la_raiz = Float64(abs(SPECS[k].build(BigFloat).f(get_ref_root(SPECS[k]))))) for k in SPEC_ORDER]
        end
        cardano = setprecision(BigFloat, REFBITS) do
            s = sqrt(BigFloat(26) / 27)
            third = inv(BigFloat(3))
            Float64(abs((1 + s)^third + (1 - s)^third - get_ref_root(SPECS["f2"])))
        end
        (tabla = DataFrame(rows), diferencia_Cardano_vs_Newton_f2 = cardano)
    end
end

# ╔═╡ 960d53ef-21ae-59eb-b912-74e2743d1d06
md"""
## IV.3 Gráfica interactiva de las funciones

Función: $(@bind s4_f Select(SPEC_OPTIONS; default = "f1"))
"""

# ╔═╡ d19d03d6-0c99-507e-8957-b208450f56c8
begin
    let
        spec = SPECS[s4_f]
        p = make_problem(spec, Float64)
        lo, hi = spec.domain
        xs = range(lo, hi; length = 801)
        ys = [p.f(x) for x in xs]
        plt = plot(xs, ys; label = "f(x)", xlabel = "x", ylabel = "f(x)", title = "$(spec.name)(x) = $(spec.expr)", color = :royalblue)
        hline!(plt, [0.0]; color = :black, linestyle = :dash, label = "")
        scatter!(plt, spec.roots, zeros(length(spec.roots)); label = "raíces reales", color = :crimson, markersize = 6)
        if minimum(abs.(spec.roots)) < 1e-3
            w = 3 * minimum(abs.(spec.roots))
            xz = range(-w, w; length = 801)
            plt2 = plot(xz, [p.f(x) for x in xz]; label = "zoom", xlabel = "x", ylabel = "f(x)", title = "ampliación alrededor de las raíces", color = :seagreen)
            hline!(plt2, [0.0]; color = :black, linestyle = :dash, label = "")
            scatter!(plt2, spec.roots, zeros(length(spec.roots)); label = "raíces", color = :crimson, markersize = 6)
            plot(plt, plt2; layout = (2, 1), size = (820, 640))
        else
            plt
        end
    end
end

# ╔═╡ 92d754fb-8f9d-5d68-8d69-6a08d851d988
md"""
## IV.4 Pruebas internas del motor

Antes de usar el motor en los experimentos se comprueban propiedades que deben cumplirse **siempre**: conteo exacto de evaluaciones, convergencia básica y cota de la bisección. Un ❌ aquí indica un error de implementación.
"""

# ╔═╡ bb69f550-96c0-588a-88a3-9d7fd47e1c46
begin
    let
        f1 = SPECS["f1"]
        ck = StopRule(maxiter = 3, detect_stagnation = false)
        rn = run_method(f1, Newton(), Float64; x0 = 1.0, rule = ck)
        rh = run_method(f1, Halley(), Float64; x0 = 1.0, rule = ck)
        rs = run_method(f1, Steffensen(:identity), Float64; x0 = 1.0, rule = ck)
        rc = run_method(f1, Secant(), Float64; x0 = 1.0, rule = ck)
        rm = run_method(f1, Shamanskii(2), Float64; x0 = 1.0, rule = ck)
        rb = run_method(f1, Bisection(), Float64; rule = StopRule(maxiter = 30, detect_stagnation = false))
        rbig = run_method(f1, Newton(), BigFloat; x0 = 1.0, rule = StopRule(maxiter = 12))
        r32 = run_method(f1, Newton(), Float32; x0 = 1.0, rule = StopRule(maxiter = 30))
        w0 = f1.bracket[2] - f1.bracket[1]
        bis_ok = all(rb.err[k] <= w0 / 2.0^k * (1 + 1e-12) for k in 1:length(rb.err))
        checks = [
            ("Newton: evaluaciones = (iter+1) f, iter f′", rn.hist[end] == (4, 3, 0, 0)),
            ("Halley: (iter+1) f, iter f′, iter f″", rh.hist[end] == (4, 3, 3, 0)),
            ("Steffensen: 2·iter+1 evaluaciones de f", rs.hist[end] == (7, 0, 0, 0)),
            ("Secante: iter+2 evaluaciones de f", rc.hist[end] == (5, 0, 0, 0)),
            ("Shamanskii m=2: 2·iter+1 f y iter f′", rm.hist[end] == (7, 3, 0, 0)),
            ("Bisección: |c_n − r| ≤ (b−a)/2^(n+1) en todo n", bis_ok),
            ("Newton Float64 sobre f₁: error relativo < 1e-15 al estancarse", run_method(f1, Newton(), Float64; x0 = 1.0, rule = StopRule(maxiter = 50)).err[end] / f1.roots[1] < 1e-15),
            ("Newton BigFloat 100 dígitos: error < 1e-95", rbig.err[end] < 1e-95),
            ("Newton Float32 llega al nivel de ε(Float32)", r32.err[end] < 3 * Float64(eps(Float32)) * f1.roots[1]),
        ]
        DataFrame(prueba = [c[1] for c in checks], resultado = [c[2] ? "✅" : "❌" for c in checks])
    end
end

# ╔═╡ 9fa8b436-9f5b-5d51-98e6-8ef471487c5a
md"""
## Preguntas de reflexión — Sección IV

1. ¿Qué fenómeno aísla cada función y por qué no basta con ``f_1`` para estudiar el problema?
2. En ``f_6`` la raíz es ``10^{-8}`` y ``\varepsilon_{64}\approx2\times10^{-16}``. ¿Cuál es, entonces, la precisión *relativa* alcanzable? ¿Cambia al usar un criterio absoluto?
3. ``f_4`` y ``f_4^{\exp}`` son la misma función. ¿Por qué un programa podría resolver una bien y otra mal?
4. ¿Por qué el teorema global de Newton (función convexa creciente) no se aplica a ``f_2`` pero sí a ``f_5``?
"""

# ╔═╡ e1a05000-1111-4000-8000-000000000001
md"""
# Sección V. Experimento 1: Orden de convergencia y constantes asintóticas

El objetivo de este experimento es contrastar la **hipótesis H1**: en una raíz simple y con suficiente
precisión (`BigFloat`, 100 dígitos), los órdenes observados ``p_n = \frac{\ln|e_{n+1}/e_n|}{\ln|e_n/e_{n-1}|}``
y las constantes asintóticas ``\lambda_{\text{obs}} = |e_{n+1}| / |e_n|^{p}`` reproducen las fórmulas
derivadas en la Sección II. En `Float32` y `Float64` veremos cómo el suelo de redondeo trunca la
ventana asintótica tras muy pocas iteraciones.

Función: $(@bind s5_f Select(SPEC_OPTIONS; default = "f1")) &nbsp;&nbsp;
Precisión: $(@bind s5_t Select(TYPE_OPTIONS; default = "big")) &nbsp;&nbsp;
Pasos de Shamanskii ``m``: $(@bind s5_m Slider(2:6; default = 2, show_value = true)) &nbsp;&nbsp;
``x_0`` opcional (vacío = por defecto): $(@bind s5_x0 TextField(default = ""))
"""

# ╔═╡ e1a05000-1111-4000-8000-000000000002
begin
    "Ejecuta el conjunto de siete métodos principales sobre `spec` en tipo `T` y resume orden y constante."
    function run_exp1_suite(spec::ProblemSpec, ::Type{T}, msteps::Int, x0_txt::AbstractString) where {T<:AbstractFloat}
        meths = RootMethod[
            Bisection(),
            FixedPoint(1),
            Secant(),
            Newton(),
            Steffensen(:identity),
            Halley(),
            Shamanskii(msteps),
        ]
        rule = StopRule(maxiter = 80, detect_stagnation = true)
        p_big = with_precision(BigFloat; digits = 100) do
            make_problem(spec, BigFloat)
        end
        results = [run_method(spec, m, T; x0 = pick_x0(spec, m, x0_txt), rule = rule) for m in meths]
        rows = map(zip(meths, results)) do (m, r)
            p_th = theory_order(m)
            os = order_summary(r)
            lam_th = spec.mult == 1 ? theory_constant(m, p_big) : NaN
            lam_obs = m isa Bisection ? NaN : observed_constant(r, p_th)
            lin_f = (m isa Bisection || m isa FixedPoint || (!isnan(os.p_med) && os.p_med < 1.25)) ? linear_factor(r) : NaN
            (
                metodo = r.method,
                estado = "$(r.status) ($(r.reason))",
                iter = r.iters,
                error_final = r.err[end],
                p_teorico = m isa Bisection ? "1 (cota)" : @sprintf("%.3f", p_th),
                p_obs_ultimo = m isa Bisection ? NaN : round(os.p_last; digits = 4),
                p_obs_mediana = m isa Bisection ? NaN : round(os.p_med; digits = 4),
                lambda_teorica = isnan(lam_th) ? NaN : lam_th,
                lambda_obs = lam_obs,
                factor_lineal = lin_f,
            )
        end
        return (methods = meths, results = results, table = DataFrame(rows))
    end
end

# ╔═╡ e1a05000-1111-4000-8000-000000000003
begin
    let
        spec = SPECS[s5_f]
        T = type_of(s5_t)
        suite = run_exp1_suite(spec, T, s5_m, s5_x0)
        suite.table
    end
end

# ╔═╡ e1a05000-1111-4000-8000-000000000004
begin
    let
        spec = SPECS[s5_f]
        T = type_of(s5_t)
        suite = run_exp1_suite(spec, T, s5_m, s5_x0)
        p1 = plot_error_history(suite.results; title = "$(spec.name) en $(T): convergencia del error")
        p2 = plot_orders(suite.results, suite.methods; ylim = (0.0, max(5.0, Float64(s5_m) + 2.0)),
                         title = "$(spec.name) en $(T): orden observado pₙ frente a teoría")
        plot(p1, p2; layout = (2, 1), size = (820, 740))
    end
end

# ╔═╡ e1a05000-1111-4000-8000-000000000005
begin
    let
        # Verificación cuantitativa de H1 en BigFloat (100 dígitos) sobre f₁(x) = x² - 2
        spec = SPECS["f1"]
        p_big = with_precision(BigFloat; digits = 100) do
            make_problem(spec, BigFloat)
        end
        h1_meths = RootMethod[Secant(), Newton(), Steffensen(:identity), Halley(), Shamanskii(2), Shamanskii(3)]
        rule = StopRule(maxiter = 40, detect_stagnation = true)
        rows = map(h1_meths) do m
            res = run_method(spec, m, BigFloat; rule = rule)
            os = order_summary(res)
            pth = theory_order(m)
            lth = theory_constant(m, p_big)
            lobs = observed_constant(res, pth)
            err_p = abs(os.p_last - pth)
            err_lam_rel = abs(lobs - lth) / lth
            (
                metodo = res.method,
                p_teorico = round(pth; digits = 5),
                p_observado = round(os.p_last; digits = 5),
                dif_p = err_p,
                lambda_teorica = round(lth; digits = 6),
                lambda_observada = round(lobs; digits = 6),
                error_rel_lambda = err_lam_rel,
                cumple_H1 = (err_p < 0.05 && err_lam_rel < 0.02) ? "✅" : "❌",
            )
        end
        DataFrame(rows)
    end
end

# ╔═╡ e1a05000-1111-4000-8000-000000000006
md"""
**Lectura de H1.** En `f₁` con 100 dígitos (`BigFloat`), cada método muestra su orden asintótico limpio y su
constante teórica: Newton alcanza ``p \approx 2`` con ``\lambda = |a_2| \approx 0{,}353553``; Steffensen alcanza
``p \approx 2`` con ``\lambda = |a_2(1+f'(r))| \approx 1{,}353553`` (casi cuatro veces mayor que Newton por la
perturbación de la pendiente); Halley alcanza ``p \approx 3`` con ``\lambda = 0{,}125``; Shamanskii ``m=2`` alcanza
``p \approx 3`` con ``\lambda = 2a_2^2 = 0{,}25``; y la secante sigue ``\varphi \approx 1{,}61803``.

Cambie el selector de precisión arriba a `Float64` o `Float32`: observará que para Halley o Shamanskii quedan
apenas 1 o 2 ternas válidas sobre el suelo de redondeo ``50\varepsilon|r|``, por lo que medir el orden en
precisión estándar requiere cuidados y a veces resulta imposible sin `BigFloat`. En `f₄`, todos los métodos
salvo las modificaciones colapsan a ``p \approx 1`` (Sección IX).

## Preguntas de reflexión — Sección V

1. ¿Por qué Steffensen tiene el mismo orden cuadrático que Newton en `f₁`, pero su constante asintótica es mayor? ¿Qué ocurre cuando ``|f'(r)|`` es grande (pruebe `f₅`)?
2. ¿Por qué en `f₆` (`x₀ = 1`) los primeros ~25 pasos de Newton muestran ``p_n \approx 1`` antes de saltar a ``p_n \approx 2``?
3. Si cambia la precisión de `BigFloat` a `Float32`, ¿por qué algunas celdas de `p_obs` quedan en `NaN` para Halley o Shamanskii?
"""

# ╔═╡ e2a06000-1111-4000-8000-000000000001
md"""
# Sección VI. Experimento 2: Precisión de máquina, suelo de error y cancelación

Contrastamos aquí dos hipótesis complementarias:

* **H2 (suelo de precisión):** en `Float32` y `Float64`, un orden mayor hace que el método *llegue antes* al
  suelo de redondeo ``\sim\varepsilon_{\text{mach}}\max(|r|,1)``, pero **no** produce una raíz más exacta.
* **H7 (cancelación):** las expresiones con cancelación (``f_4^{\exp}`` frente a ``f_4``) y las derivadas por
  diferencias finitas sufren un compromiso entre truncamiento y redondeo, con un paso óptimo ``h^*`` y un suelo
  de error muy superior a ``\varepsilon_{\text{mach}}``.

Función: $(@bind s6_f Select(SPEC_OPTIONS; default = "f1")) &nbsp;&nbsp;
Precisión para dif. finitas: $(@bind s6_t Select(TYPE_OPTIONS[1:2]; default = "f64")) &nbsp;&nbsp;
Exponente del paso personalizado ``h = 10^k``: $(@bind s6_k Slider(-15.0:0.5:-1.0; default = -8.0, show_value = true))
"""

# ╔═╡ e2a06000-1111-4000-8000-000000000002
begin
    "Newton con paso relativo personalizado `hval` (diferencias finitas hacia adelante con paso efectivo `(x+h)-x`)."
    function solve_newton_custom_fd(p::Problem{T}, x0, hval::Real; rule::StopRule = StopRule()) where {T<:AbstractFloat}
        ev = Evals()
        F(x) = (ev.nf += 1; p.f(x))
        hT = T(hval)
        step = function (x, fx)
            xh = x + hT * max(abs(x), one(T))
            xh == x && throw(BreakdownError(:increment_lost))
            d = (F(xh) - fx) / (xh - x)
            (d == 0 || !isfinite(d)) && throw(BreakdownError(:zero_derivative))
            xn = x - fx / d
            return xn, F(xn)
        end
        x = T(x0)
        return drive("Newton FD (h=$(@sprintf("%.1e", hval)))", p, rule, step, [x], [F(x)], ev)
    end

    "Mide el error relativo máximo de las diferencias finitas adelante y centrales sobre `xs_eval` para un barrido de `h = 10^k`."
    function fd_error_sweep(spec::ProblemSpec, ::Type{T}, xs_eval::AbstractVector{<:Real}, exponents) where {T<:AbstractFloat}
        p_big = with_precision(BigFloat; digits = 100) do
            make_problem(spec, BigFloat)
        end
        pT = make_problem(spec, T)
        hs = Float64[]
        err_fwd = Float64[]
        err_cen = Float64[]
        for k in exponents
            h = T(10.0^k)
            max_f = 0.0
            max_c = 0.0
            ok_f = true
            ok_c = true
            for xv in xs_eval
                df_ref = Float64(p_big.df(BigFloat(xv)))
                xT = T(xv)
                fx = pT.f(xT)
                xp = xT + h
                xm = xT - h
                if xp == xT
                    ok_f = false
                else
                    df_f = Float64((pT.f(xp) - fx) / (xp - xT))
                    isfinite(df_f) ? (max_f = max(max_f, abs(df_f - df_ref) / abs(df_ref))) : (ok_f = false)
                end
                if xp == xm
                    ok_c = false
                else
                    df_c = Float64((pT.f(xp) - pT.f(xm)) / (xp - xm))
                    isfinite(df_c) ? (max_c = max(max_c, abs(df_c - df_ref) / abs(df_ref))) : (ok_c = false)
                end
            end
            push!(hs, Float64(h))
            push!(err_fwd, ok_f ? max_f : NaN)
            push!(err_cen, ok_c ? max_c : NaN)
        end
        return (h = hs, fwd = err_fwd, cen = err_cen)
    end
end

# ╔═╡ e2a06000-1111-4000-8000-000000000003
begin
    let
        # VI.1 Suelo de error por precisión (Float32 vs Float64 vs BigFloat)
        spec = SPECS[s6_f]
        meths = RootMethod[Newton(), Secant(), Steffensen(:identity), Halley(), Shamanskii(2)]
        rule = StopRule(maxiter = 60, detect_stagnation = true)
        rows = NamedTuple[]
        for (tlabel, T) in [("Float32", Float32), ("Float64", Float64), ("BigFloat (100 dig.)", BigFloat)]
            for m in meths
                r = run_method(spec, m, T; rule = rule)
                push!(rows, (
                    precision = tlabel,
                    metodo = r.method,
                    estado = "$(r.status) ($(r.reason))",
                    iter = r.iters,
                    error_abs = r.err[end],
                    error_rel = r.err[end] / r.rabs,
                    residuo = Float64(abs(r.fx[end])),
                    eps_mach = Float64(eps(T)),
                ))
            end
        end
        DataFrame(rows)
    end
end

# ╔═╡ e2a06000-1111-4000-8000-000000000004
begin
    let
        # Flotantes Float64 vecinos a √2 en f₁(x) = x² - 2: el residuo mínimo no es cero
        rref = get_ref_root(SPECS["f1"])
        r64 = Float64(rref)
        cand = [prevfloat(r64), r64, nextfloat(r64)]
        DataFrame(
            flotante = ["prevfloat(√2)", "Float64(√2)", "nextfloat(√2)"],
            valor = [fmt(c; sig = 17) for c in cand],
            error_abs = [Float64(abs(BigFloat(c) - rref)) for c in cand],
            residuo_f1 = [abs(c^2 - 2.0) for c in cand],
        )
    end
end

# ╔═╡ e2a06000-1111-4000-8000-000000000005
begin
    let
        # VI.2 Cancelación en f₄ vs f₄ᵉˣᵖ: evaluación alrededor de x = 1 y efecto sobre la raíz
        p4 = make_problem(SPECS["f4"], Float64)
        p4e = make_problem(SPECS["f4exp"], Float64)
        deltas = 10.0 .^ range(-8.0, -1.0; length = 160)
        y_fac = [abs(p4.f(1.0 + d)) for d in deltas]
        y_exp = [abs(p4e.f(1.0 + d)) for d in deltas]
        plt = plot(deltas, logsafe(y_fac); xscale = :log10, yscale = :log10,
                   label = "|f₄(1+δ)| = |(1+δ−1)³| (factorizada)", xlabel = "δ = x − 1", ylabel = "|f(1+δ)|",
                   title = "Cancelación catastrófica en (x − 1)³ desarrollado (Float64)", color = :royalblue)
        plot!(plt, deltas, logsafe(y_exp); label = "|f₄ᵉˣᵖ(1+δ)| (desarrollada)", color = :crimson)
        hline!(plt, [eps(Float64)]; color = :black, linestyle = :dash, label = "ε₆₄ ≈ 2,22e−16")
        vline!(plt, [eps(Float64)^(1/3)]; color = :darkorange, linestyle = :dot, label = "ε₆₄^(1/3) ≈ 6,06e−6")

        comp_rows = NamedTuple[]
        for (tname, T) in [("Float32", Float32), ("Float64", Float64)]
            for sk in ("f4", "f4exp")
                sp = SPECS[sk]
                for m in (Bisection(), Newton(), ModifiedNewton(3))
                    res = run_method(sp, m, T; rule = StopRule(maxiter = 100))
                    push!(comp_rows, (
                        tipo = tname,
                        funcion = sp.name,
                        metodo = res.method,
                        estado = "$(res.status) ($(res.reason))",
                        iter = res.iters,
                        error_abs = res.err[end],
                        residuo = Float64(abs(res.fx[end])),
                        cota_eps_1_3 = Float64(eps(T))^(1/3),
                    ))
                end
            end
        end
        (grafico = plt, tabla = DataFrame(comp_rows))
    end
end

# ╔═╡ e2a06000-1111-4000-8000-000000000006
begin
    let
        # VI.3 Curva en V de diferencias finitas y Newton con paso h personalizado
        spec = SPECS[s6_f]
        sw64 = fd_error_sweep(spec, Float64, [1.1, 1.3, 1.7, 2.1, 2.4], -16.0:0.5:-1.0)
        sw32 = fd_error_sweep(spec, Float32, [1.1, 1.3, 1.7, 2.1, 2.4], -8.0:0.5:-1.0)
        plt = plot(sw64.h, logsafe(sw64.fwd); xscale = :log10, yscale = :log10, marker = :circle, markersize = 3,
                   label = "Adelante (Float64)", xlabel = "paso h", ylabel = "error relativo máx. en f′",
                   title = "$(spec.name): truncamiento O(h)/O(h²) frente a cancelación O(ε/h)")
        plot!(plt, sw64.h, logsafe(sw64.cen); marker = :square, markersize = 3, label = "Centrales (Float64)")
        plot!(plt, sw32.h, logsafe(sw32.fwd); linestyle = :dash, marker = :utriangle, markersize = 3, label = "Adelante (Float32)")
        plot!(plt, sw32.h, logsafe(sw32.cen); linestyle = :dash, marker = :diamond, markersize = 3, label = "Centrales (Float32)")
        vline!(plt, [sqrt(eps(Float64)), eps(Float64)^(1/3)]; color = :gray, linestyle = :dot, label = "h* teórica Float64")

        T = type_of(s6_t)
        pT = make_problem(spec, T)
        rule = StopRule(maxiter = 50, detect_stagnation = true)
        r_ana = run_method(spec, Newton(), T; rule = rule)
        r_fwd = run_method(spec, NewtonFD(:forward), T; rule = rule)
        r_cen = run_method(spec, NewtonFD(:central), T; rule = rule)
        r_cus = with_precision(T) do
            solve_newton_custom_fd(pT, spec.x0, 10.0^s6_k; rule = rule)
        end
        tab = results_table([r_ana, r_fwd, r_cen, r_cus])
        (grafico = plt, tabla_newton_fd = tab)
    end
end

# ╔═╡ e2a06000-1111-4000-8000-000000000007
md"""
**Lectura de H2 y H7.**
1. **Suelo de máquina (H2):** En `f₁`, `Float64(√2)` deja un residuo ``|(Float64(\sqrt{2}))^2 - 2| \approx 4{,}44\times 10^{-16}``
   y el residuo de `prevfloat` es ``\approx 4{,}44\times 10^{-16}`` o ``8{,}88\times 10^{-16}``: **ningún número `Float64` anula exactamente ``x^2 - 2``**.
   Por eso Halley (orden 3) y Newton (orden 2) terminan con el mismo error final en `Float32` y en `Float64`.
2. **Cancelación polinomial (H7):** Aunque ``f_4`` y ``f_4^{\exp}`` son matemáticamente idénticas, al expandir ``x^3-3x^2+3x-1`` los
   términos de signo opuesto cerca de ``x=1`` suman ``\sim 1`` pero su valor real es ``\sim \delta^3``. En cuanto ``\delta^3 \lesssim \varepsilon``,
   la evaluación queda dominada por ruido de redondeo y el error alcanzable en la raíz se estanca cerca de ``\varepsilon^{1/3} \approx 6\times 10^{-6}`` en `Float64`.
3. **Diferencias finitas (H7):** La curva en V confirma que reducir ``h`` por debajo de ``\sqrt{\varepsilon}`` (adelante) o ``\varepsilon^{1/3}`` (centrales)
   **empeora** la derivada por cancelación. Al mover el deslizador ``k`` hacia ``-15``, el paso personalizado sufre cancelación y falla o se estanca lejos;
   hacia ``-1``, pierde la convergencia cuadrática y tarda muchas iteraciones (``O(h|e_n|)``).

## Preguntas de reflexión — Sección VI

1. ¿Por qué `NewtonFD(:central)` con paso óptimo ``h \approx \varepsilon^{1/3}`` conserva prácticamente la misma precisión final que Newton analítico en `Float64`, pero cuesta 3 evaluaciones de `f` por iteración?
2. En la gráfica de ``f_4^{\exp}``, explique por qué la curva de ``|f_4^{\exp}(1+\delta)|`` se aplana en ``\sim\varepsilon_{64}`` cuando ``\delta < 6\times 10^{-6}``, mientras la de ``f_4`` sigue cayendo como ``\delta^3``.
3. ¿Por qué aumentar el orden de 2 a 3 no reduce el error final en `Float32`?
"""

# ╔═╡ e3a07000-1111-4000-8000-000000000001
md"""
# Sección VII. Experimento 3: Sensibilidad al dato inicial y cuencas de atracción

Los teoremas clásicos garantizan convergencia **local**. Aquí exploramos la **hipótesis H4**: el tamaño de la
cuenca de atracción *no* está ordenado por el orden de convergencia, y teoremas globales ideales (como el de
Newton para funciones crecientes y convexas) pueden fallar por desbordamiento en punto flotante.

Función: $(@bind s7_f Select(SPEC_OPTIONS; default = "f2")) &nbsp;&nbsp;
Precisión: $(@bind s7_t Select(["f32" => "Float32", "f64" => "Float64"]; default = "f64")) &nbsp;&nbsp;
Puntos en el dominio: $(@bind s7_n Slider(81:40:281; default = 161, show_value = true)) &nbsp;&nbsp;
Dato inicial ``x_0`` para el caso ``f_5``: $(@bind s7_x0 Slider(-8.0:0.5:8.0; default = -5.0, show_value = true))
"""

# ╔═╡ e3a07000-1111-4000-8000-000000000002
begin
    "Clasifica cada punto inicial de `spec.domain` según convergencia a raíz 1, otra raíz real, estancamiento/maxiter o fallo/divergencia."
    function basin_sweep(spec::ProblemSpec, ::Type{T}, npts::Int) where {T<:AbstractFloat}
        xs0 = collect(range(spec.domain[1], spec.domain[2]; length = npts))
        meths = RootMethod[
            Newton(),
            Secant(),
            Halley(),
            Steffensen(:identity),
            Steffensen(:tanh),
            Steffensen(:clip),
            Shamanskii(2),
            FixedPoint(1),
        ]
        scale = max(1e-8, minimum(abs.(spec.roots)))
        tolx = (T === Float32 ? 1e-5 : 1e-11) * min(1.0, scale)
        hit_tol = (T === Float32 ? 5e-3 : 1e-6) * scale
        rule = StopRule(tolx = tolx, maxiter = 60, detect_stagnation = true, track_error = false)
        pT = make_problem(spec, T)

        outcomes = Matrix{Int}(undef, length(meths), npts)
        iters_mat = Matrix{Float64}(undef, length(meths), npts)
        summary_rows = NamedTuple[]

        for (i, m) in enumerate(meths)
            c_r1 = 0
            c_rother = 0
            c_fail = 0
            c_max = 0
            conv_iters = Int[]
            for (j, x0) in enumerate(xs0)
                res = solve(m, pT, x0; rule = rule)
                xf = Float64(res.x[end])
                dists = [abs(xf - r) for r in spec.roots]
                dmin, ridx = findmin(dists)
                ok_hit = isfinite(xf) && dmin < hit_tol && (res.status in (:converged, :stagnated) || res.reason === :increment_lost)
                if ok_hit
                    if ridx == 1
                        outcomes[i, j] = 1
                        c_r1 += 1
                    else
                        outcomes[i, j] = 2
                        c_rother += 1
                    end
                    iters_mat[i, j] = Float64(res.iters)
                    push!(conv_iters, res.iters)
                elseif res.status === :failure || res.status === :diverged
                    outcomes[i, j] = -2
                    iters_mat[i, j] = NaN
                    c_fail += 1
                else
                    outcomes[i, j] = -1
                    iters_mat[i, j] = NaN
                    c_max += 1
                end
            end
            pct(k) = round(100 * k / npts; digits = 1)
            push!(summary_rows, (
                metodo = method_label(m),
                orden = round(theory_order(m); digits = 3),
                conv_total_pct = pct(c_r1 + c_rother),
                raiz_principal_pct = pct(c_r1),
                otra_raiz_pct = pct(c_rother),
                maxiter_o_estanc_pct = pct(c_max),
                fallo_o_div_pct = pct(c_fail),
                iter_mediana = isempty(conv_iters) ? NaN : round(median(conv_iters); digits = 1),
            ))
        end
        return (xs0 = xs0, methods = meths, outcomes = outcomes, iters = iters_mat, summary = DataFrame(summary_rows))
    end
end

# ╔═╡ e3a07000-1111-4000-8000-000000000003
begin
    let
        spec = SPECS[s7_f]
        T = type_of(s7_t)
        bs = basin_sweep(spec, T, s7_n)
        bs.summary
    end
end

# ╔═╡ e3a07000-1111-4000-8000-000000000004
begin
    let
        spec = SPECS[s7_f]
        T = type_of(s7_t)
        bs = basin_sweep(spec, T, s7_n)
        labels = [method_label(m) for m in bs.methods]
        nm = length(labels)
        plt1 = plot(; xlabel = "dato inicial x₀", yticks = (1:nm, labels), ylims = (0.4, nm + 0.6),
                    title = "$(spec.name) en $(T): cuencas de atracción en $(spec.domain)", legend = :outertopright)
        cats = [
            (1, "raíz principal", :royalblue),
            (2, "otra raíz real", :seagreen),
            (-1, "maxiter / estancado", :goldenrod),
            (-2, "fallo / divergencia", :crimson),
        ]
        for (code, cname, col) in cats
            xs_c = Float64[]
            ys_c = Int[]
            for i in 1:nm, j in 1:length(bs.xs0)
                if bs.outcomes[i, j] == code
                    push!(xs_c, bs.xs0[j])
                    push!(ys_c, i)
                end
            end
            if !isempty(xs_c)
                scatter!(plt1, xs_c, ys_c; label = cname, color = col, marker = :square, markersize = 4, markerstrokewidth = 0)
            end
        end
        vline!(plt1, spec.roots; color = :black, linestyle = :dash, label = "raíces")

        plt2 = plot(; xlabel = "dato inicial x₀", ylabel = "iteraciones hasta converger",
                    title = "$(spec.name) en $(T): sensibilidad del número de iteraciones")
        for (idx, ci) in enumerate([1, 3, 4, 5]) # Newton, Halley, Steffensen, Steffensen(tanh)
            plot!(plt2, bs.xs0, bs.iters[ci, :]; label = labels[ci], color = plot_color(idx), linewidth = 1.8)
        end
        plot(plt1, plt2; layout = (2, 1), size = (840, 740))
    end
end

# ╔═╡ e3a07000-1111-4000-8000-000000000005
begin
    let
        # Caso de estudio f₅(x) = eˣ - 10: Teorema global ideal vs desbordamiento en punto flotante
        sp5 = SPECS["f5"]
        rule = StopRule(maxiter = 60, detect_stagnation = true)
        rows = NamedTuple[]
        for (tname, T) in [("Float32", Float32), ("Float64", Float64), ("BigFloat (100 dig.)", BigFloat)]
            for m in (Newton(), Halley(), Steffensen(:identity), Steffensen(:tanh), Steffensen(:clip))
                r = run_method(sp5, m, T; x0 = s7_x0, rule = rule)
                x1_str = length(r.x) >= 2 ? fmt(r.x[2]; sig = 7) : "desborda en paso 1"
                push!(rows, (
                    precision = tname,
                    metodo = r.method,
                    x0 = s7_x0,
                    x1 = x1_str,
                    estado = "$(r.status) ($(r.reason))",
                    iter = r.iters,
                    error_final = r.err[end],
                ))
            end
        end
        DataFrame(rows)
    end
end

# ╔═╡ e3a07000-1111-4000-8000-000000000006
md"""
**Lectura de H4.**
* **El orden no ordena la robustez:** En `f₂` y `f₃`, Halley (orden 3) y Steffensen clásico (orden 2) pueden fallar o
  divergir en porcentajes mayores que Secante (orden 1,618) o Bisección (orden 1 en el corchete). En particular,
  Steffensen clásico usa un paso ``h_n = f(x_n)`` sin acotar: en regiones donde ``|f(x_0)|`` es grande, salta
  violentamente y fracasa; las variantes estabilizadas de Wagemakers y Periwal (2025) (`tanh` y `clip`) recuperan
  gran parte del dominio sin perder el orden cuadrático cerca de la raíz.
* **Teorema global frente a punto flotante (`f₅`):** Para ``x_0 = -5``, ``f_5'(-5) = e^{-5} \approx 0{,}00674``, de modo
  que el primer paso de Newton salta a ``x_1 \approx 1478{,}18``. En `Float64` y `Float32`, ``e^{x_1}`` desborda a `Inf`
  (`:nonfinite`), rompiendo en la primera iteración un teorema que es verdadero en ``\mathbb{R}`` (en `BigFloat`, cuyo
  exponente supera ``10^8``, la iteración sobrevive y termina convergiendo). Para ``x_0 \gg 0``, Newton retrocede
  aproximadamente 1 unidad por paso hasta acercarse a ``\ln 10``.

## Preguntas de reflexión — Sección VII

1. En `f₂`, identifique en el mapa de cuencas dónde están los extremos locales ``\pm 1/\sqrt{3}`` y explique qué les ocurre allí a Newton y a Halley.
2. En `f₅`, ¿por qué `Steffensen (:tanh)` y `Steffensen (:clip)` sobreviven en valores negativos de ``x_0`` donde `Steffensen` clásico diverge?
3. Compare las cuencas de `f₁` y `f₄ᵇ`: cuando hay más de una raíz real, ¿siempre converge Newton a la raíz más cercana a ``x_0``?
"""

# ╔═╡ e4a08000-1111-4000-8000-000000000001
md"""
# Sección VIII. Experimento 4: Costo computacional, índice de eficiencia y tiempo real

Contrastamos la **hipótesis H3**: un mayor orden reduce las iteraciones, pero **no** garantiza menor costo
total cuando ``f'`` o ``f''`` son más caras que ``f``. Medimos conteos reales de evaluaciones, costo ponderado
``C = n_f + w_1 n_{f'} + w_2 n_{f''} + n_g``, el ``m`` óptimo de Shamanskii según ``w_1``, y tiempos reales con
`BenchmarkTools`.

Función: $(@bind s8_f Select(SPEC_OPTIONS[1:6]; default = "f3")) &nbsp;&nbsp;
Costo relativo ``w_1`` de ``f'``: $(@bind s8_w1 Slider(0.25:0.25:8.0; default = 2.0, show_value = true)) &nbsp;&nbsp;
Costo relativo ``w_2`` de ``f''``: $(@bind s8_w2 Slider(0.25:0.25:8.0; default = 3.0, show_value = true)) &nbsp;&nbsp;
``m_{\max}`` Shamanskii: $(@bind s8_mmax Slider(3:8; default = 6, show_value = true))
"""

# ╔═╡ e4a08000-1111-4000-8000-000000000002
begin
    "Índice de eficiencia teórico ``p^{1/\\theta}`` dados los costos relativos `w1` (de `f'`) y `w2` (de `f''`)."
    function method_ei(m::RootMethod, w1::Real, w2::Real)
        m isa Bisection && return 1.0
        m isa FixedPoint && return 1.0
        m isa Secant && return (1 + sqrt(5.0)) / 2
        m isa Steffensen && return sqrt(2.0)
        m isa Newton && return 2.0^(1 / (1 + w1))
        m isa NewtonFD && return m.scheme === :forward ? sqrt(2.0) : 2.0^(1 / 3)
        m isa Halley && return 3.0^(1 / (1 + w1 + w2))
        m isa Shamanskii && return (m.steps + 1.0)^(1 / (m.steps + w1))
        return NaN
    end

    "Compara iteraciones, evaluaciones, costo total ponderado y rankings sobre `spec` en `Float64` hasta alcanzar `tolerr`."
    function run_exp4_costs(spec::ProblemSpec, w1::Real, w2::Real, mmax::Int)
        scale = min(1.0, max(1e-8, abs(spec.roots[1])))
        rule = StopRule(tolerr = 1e-12 * scale, maxiter = 100, detect_stagnation = true)
        meths = RootMethod[
            Bisection(),
            FixedPoint(1),
            Secant(),
            Newton(),
            NewtonFD(:forward),
            NewtonFD(:central),
            Steffensen(:identity),
            Halley(),
        ]
        for m in 2:mmax
            push!(meths, Shamanskii(m))
        end
        results = [run_method(spec, m, Float64; rule = rule) for m in meths]
        costs = [total_cost(r; w1 = w1, w2 = w2) for r in results]
        iters = [r.status === :converged ? r.iters : typemax(Int) for r in results]
        eff_costs = [results[i].status === :converged ? costs[i] : Inf for i in eachindex(results)]
        ord_iter = sortperm(iters)
        ord_cost = sortperm(eff_costs)
        rank_iter = zeros(Int, length(results))
        rank_cost = zeros(Int, length(results))
        for (pos, idx) in enumerate(ord_iter)
            rank_iter[idx] = pos
        end
        for (pos, idx) in enumerate(ord_cost)
            rank_cost[idx] = pos
        end
        rows = map(eachindex(results)) do i
            r = results[i]
            m = meths[i]
            (
                metodo = r.method,
                estado = "$(r.status) ($(r.reason))",
                iter = r.iters,
                nf = r.hist[end][1],
                ndf = r.hist[end][2],
                nd2f = r.hist[end][3],
                ng = r.hist[end][4],
                costo_total = round(costs[i]; digits = 2),
                EI_teorico = round(method_ei(m, w1, w2); digits = 4),
                rank_iter = r.status === :converged ? rank_iter[i] : missing,
                rank_costo = r.status === :converged ? rank_cost[i] : missing,
                error_final = r.err[end],
            )
        end
        return (methods = meths, results = results, table = DataFrame(rows))
    end
end

# ╔═╡ e4a08000-1111-4000-8000-000000000003
begin
    let
        spec = SPECS[s8_f]
        res = run_exp4_costs(spec, s8_w1, s8_w2, s8_mmax)
        sort(res.table, :costo_total)
    end
end

# ╔═╡ e4a08000-1111-4000-8000-000000000004
begin
    let
        spec = SPECS[s8_f]
        scale = min(1.0, max(1e-8, abs(spec.roots[1])))
        rule = StopRule(tolerr = 1e-12 * scale, maxiter = 100, detect_stagnation = true)
        sel_m = RootMethod[Secant(), Newton(), NewtonFD(:forward), Steffensen(:identity), Halley(), Shamanskii(2), Shamanskii(4)]
        sel_r = [run_method(spec, m, Float64; rule = rule) for m in sel_m]

        p_iter = plot_error_history(sel_r; title = "$(spec.name): error frente a iteraciones")
        p_cost = plot(; yscale = :log10, xlabel = "costo acumulado (w₁=$(s8_w1), w₂=$(s8_w2))",
                      ylabel = "error absoluto |xₙ − r|", title = "$(spec.name): error frente a costo ponderado")
        for (i, r) in enumerate(sel_r)
            cc = cum_cost(r; w1 = s8_w1, w2 = s8_w2)
            plot!(p_cost, cc, logsafe(r.err); label = r.method, marker = :circle, markersize = 3, color = plot_color(i))
        end
        plot(p_iter, p_cost; layout = (2, 1), size = (840, 740))
    end
end

# ╔═╡ e4a08000-1111-4000-8000-000000000005
begin
    let
        # Barrido del m óptimo de Shamanskii según el costo relativo w₁ de f'
        spec = SPECS[s8_f]
        scale = min(1.0, max(1e-8, abs(spec.roots[1])))
        rule = StopRule(tolerr = 1e-12 * scale, maxiter = 100, detect_stagnation = true)
        ws = [0.5, 1.0, 2.0, 4.0, 8.0]
        ms = 1:8
        plt = plot(; xlabel = "pasos internos m de Shamanskii", ylabel = "costo total ponderado",
                   title = "$(spec.name): costo de Shamanskii(m) según w₁ = costo(f′)/costo(f)",
                   xticks = collect(ms))
        rows = NamedTuple[]
        for (wi, w1) in enumerate(ws)
            cs = [total_cost(run_method(spec, Shamanskii(m), Float64; rule = rule); w1 = w1, w2 = 0.0) for m in ms]
            plot!(plt, collect(ms), cs; label = "w₁ = $(w1)", marker = :circle, markersize = 4, color = plot_color(wi))
            best_c, best_i = findmin(cs)
            eis = [(m + 1.0)^(1 / (m + w1)) for m in ms]
            _, best_ei_i = findmax(eis)
            push!(rows, (w1 = w1, m_opt_medido = ms[best_i], costo_min = round(best_c; digits = 2),
                         m_opt_EI = ms[best_ei_i], costo_Newton_m1 = round(cs[1]; digits = 2)))
        end
        (grafico = plt, m_optimo_tabla = DataFrame(rows))
    end
end

# ╔═╡ e4a08000-1111-4000-8000-000000000006
begin
    let
        # Tiempos reales con BenchmarkTools: f₃ estándar vs problema con f' costosa (simulación de jacobiano caro)
        rule = StopRule(tolerr = 1e-12, maxiter = 60, detect_stagnation = true)
        p_f3 = make_problem(SPECS["f3"], Float64)
        function heavy_df(x::T) where {T<:AbstractFloat}
            s = zero(T)
            for k in 1:40
                s += (cos(x + T(k) / 1000) - cos(x + T(k) / 1000))
            end
            return -sin(x) - one(T) + s
        end
        p_heavy = Problem{Float64}(:f3_heavy, p_f3.f, heavy_df, p_f3.d2f, p_f3.d3f, p_f3.forms,
                                   p_f3.rref, p_f3.rabs, p_f3.bracket, p_f3.mult)

        bench_meths = RootMethod[Secant(), Newton(), NewtonFD(:forward), Steffensen(:identity), Halley(), Shamanskii(2), Shamanskii(4)]
        rows = NamedTuple[]
        for m in bench_meths
            r1 = solve(m, p_f3, 1.0; rule = rule)
            r2 = solve(m, p_heavy, 1.0; rule = rule)
            t1_us = 1e6 * (@belapsed solve($m, $p_f3, 1.0; rule = $rule) samples = 10 seconds = 0.05)
            t2_us = 1e6 * (@belapsed solve($m, $p_heavy, 1.0; rule = $rule) samples = 10 seconds = 0.05)
            push!(rows, (
                metodo = method_label(m),
                iter_f3 = r1.iters,
                evals_f_df_d2f = "$(r1.hist[end][1]) / $(r1.hist[end][2]) / $(r1.hist[end][3])",
                tiempo_f3_us = round(t1_us; digits = 2),
                tiempo_df_cara_us = round(t2_us; digits = 2),
            ))
        end
        DataFrame(rows)
    end
end

# ╔═╡ e4a08000-1111-4000-8000-000000000007
md"""
!!! note "Sobre las mediciones de tiempo real"
    Los microsegundos medidos con `BenchmarkTools` dependen del procesador, de la caché y del compilador.
    Las conclusiones estructurales de **H3** se apoyan en el conteo exacto de evaluaciones y el costo ponderado;
    los tiempos reales solo ilustran cómo el ranking cambia en ejecución cuando calcular ``f'`` es costoso.

**Lectura de H3.**
* Al pasar del eje de iteraciones al eje de **costo acumulado**, Halley (orden 3) suele quedar por detrás de
  Newton y de la secante en cuanto ``w_1 + w_2 \ge 2``, confirmando que su ventaja teórica en ``\mathrm{EI}``
  (``3^{1/3}\approx 1{,}442`` frente a ``2^{1/2}\approx 1{,}414``) es frágil y desaparece si ``f''`` cuesta más que ``f``.
* En el barrido de Shamanskii, ``m=1`` (Newton) gana cuando ``w_1`` es pequeño, pero para ``w_1 \ge 2`` un ``m \ge 2``
  reduce el costo total porque amortiza el cálculo de ``f'``; si ``m`` crece demasiado, las iteraciones extra de ``f``
  vuelven a encarecer el método.
* En la tabla temporal, con `f₃` barata gana Newton o Halley por poca sobrecarga, pero en cuanto `f'` exige
  más cómputo (`tiempo_df_cara_us`), **Secante** y **Shamanskii (`m=2..4`)** superan claramente a Newton en tiempo real.

## Preguntas de reflexión — Sección VIII

1. ¿Por qué `NewtonFD(:forward)` tiene el mismo índice de eficiencia teórico ``\sqrt{2}`` que Steffensen, y cuándo conviene más uno que el otro?
2. Con `w₁ = 4` y `w₂ = 6`, ¿qué método ocupa el primer puesto por iteraciones y cuál por costo total en `f₃`?
3. ¿Por qué en Shamanskii el ``m`` óptimo empírico puede diferir en ``\pm 1`` del ``m`` que maximiza el ``\mathrm{EI}`` asintótico?
"""

# ╔═╡ e5a09000-1111-4000-8000-000000000001
md"""
# Sección IX. Experimento 5: Raíces múltiples, degradación y modificaciones

Contrastamos aquí la **hipótesis H5**: cuando ``r`` tiene multiplicidad ``k \ge 2``, Newton y Steffensen se
degradan a convergencia **lineal** con factor ``(k-1)/k``, Halley a ``(k-1)/(k+1)``, y Shamanskii pierde el orden
``m+1`` volviéndose lineal con factor ``a_m``. En cambio, **Newton modificado** (con ``k`` conocida) y
**Newton–Schröder** (``k`` desconocida) recuperan el orden cuadrático.

Problema: $(@bind s9_prob Select(["f4b" => "f₄ᵇ(x) = (x−1)³(x+2)", "f4" => "f₄(x) = (x−1)³", "f4exp" => "f₄ᵉˣᵖ(x) = x³−3x²+3x−1", "power_k" => "(x−1)^k (control k)"]; default = "f4b")) &nbsp;&nbsp;
Multiplicidad ``k`` (para ``(x-1)^k``): $(@bind s9_k Slider(2:6; default = 3, show_value = true)) &nbsp;&nbsp;
Precisión: $(@bind s9_t Select(TYPE_OPTIONS; default = "big"))
"""

# ╔═╡ e5a09000-1111-4000-8000-000000000002
begin
    "Devuelve el factor lineal teórico para una raíz de multiplicidad `k`."
    function theory_mult_factor(m::RootMethod, k::Int)
        k <= 1 && return NaN
        (m isa Newton || m isa Steffensen) && return (k - 1) / k
        m isa Halley && return (k - 1) / (k + 1)
        m isa Shamanskii && return shamanskii_linear_factor(k, m.steps)
        return NaN
    end

    "Ejecuta los métodos estándar y las modificaciones para raíces múltiples sobre `spec` en tipo `T`."
    function run_exp5_mult(spec::ProblemSpec, ::Type{T}) where {T<:AbstractFloat}
        k = spec.mult
        meths = RootMethod[
            Newton(),
            Secant(),
            Steffensen(:identity),
            Halley(),
            Shamanskii(2),
            Shamanskii(3),
            ModifiedNewton(k),
            SchroederNewton(),
        ]
        rule = StopRule(maxiter = 60, detect_stagnation = true)
        results = [run_method(spec, m, T; rule = rule) for m in meths]
        rows = map(zip(meths, results)) do (m, r)
            os = order_summary(r)
            fl_obs = linear_factor(r)
            fl_th = theory_mult_factor(m, k)
            (
                metodo = r.method,
                estado = "$(r.status) ($(r.reason))",
                iter = r.iters,
                error_final = r.err[end],
                orden_obs = round(os.p_last; digits = 4),
                factor_lineal_obs = round(fl_obs; digits = 5),
                factor_lineal_teorico = isnan(fl_th) ? NaN : round(fl_th; digits = 5),
            )
        end
        return (methods = meths, results = results, table = DataFrame(rows))
    end
end

# ╔═╡ e5a09000-1111-4000-8000-000000000003
begin
    let
        spec = s9_prob == "power_k" ? make_power_spec(s9_k) : SPECS[s9_prob]
        T = type_of(s9_t)
        res = run_exp5_mult(spec, T)
        res.table
    end
end

# ╔═╡ e5a09000-1111-4000-8000-000000000004
begin
    let
        spec = s9_prob == "power_k" ? make_power_spec(s9_k) : SPECS[s9_prob]
        T = type_of(s9_t)
        res = run_exp5_mult(spec, T)
        plot_error_history(res.results; title = "$(spec.name) (k=$(spec.mult)) en $(T): lineal vs cuadrática")
    end
end

# ╔═╡ e5a09000-1111-4000-8000-000000000005
begin
    let
        # Verificación sistemática sobre la familia (x - 1)^k (k = 2..5) en BigFloat (100 dígitos)
        rule = StopRule(maxiter = 50, detect_stagnation = true)
        rows = NamedTuple[]
        for k in 2:5
            sp = make_power_spec(k)
            rn = run_method(sp, Newton(), BigFloat; rule = rule)
            rs = run_method(sp, Steffensen(:identity), BigFloat; rule = rule)
            rh = run_method(sp, Halley(), BigFloat; rule = rule)
            rm2 = run_method(sp, Shamanskii(2), BigFloat; rule = rule)
            rmn = run_method(sp, ModifiedNewton(k), BigFloat; rule = rule)
            push!(rows, (
                k = k,
                Newton_obs = round(linear_factor(rn); digits = 5),
                Newton_teo = round((k - 1) / k; digits = 5),
                Steff_obs = round(linear_factor(rs); digits = 5),
                Halley_obs = round(linear_factor(rh); digits = 5),
                Halley_teo = round((k - 1) / (k + 1); digits = 5),
                Sham2_obs = round(linear_factor(rm2); digits = 5),
                Sham2_teo = round(shamanskii_linear_factor(k, 2); digits = 5),
                ModNewton_p = round(order_summary(rmn).p_last; digits = 4),
            ))
        end
        DataFrame(rows)
    end
end

# ╔═╡ e5a09000-1111-4000-8000-000000000006
begin
    let
        # Contraste en Float64 entre f₄ (potencia pura), f₄ᵇ (genérica) y f₄ᵉˣᵖ (cancelación)
        rule = StopRule(maxiter = 100, detect_stagnation = true)
        rows = NamedTuple[]
        for sk in ("f4", "f4b", "f4exp")
            sp = SPECS[sk]
            for m in (Newton(), ModifiedNewton(3), SchroederNewton())
                r = run_method(sp, m, Float64; rule = rule)
                push!(rows, (
                    funcion = sp.name,
                    metodo = r.method,
                    estado = "$(r.status) ($(r.reason))",
                    iter = r.iters,
                    error_final = r.err[end],
                    residuo = Float64(abs(r.fx[end])),
                ))
            end
        end
        DataFrame(rows)
    end
end

# ╔═╡ e5a09000-1111-4000-8000-000000000007
md"""
**Lectura de H5.**
* En escala logarítmica, Newton, Steffensen, Halley, Secante y Shamanskii dibujan **rectas** (convergencia lineal)
  sobre `f₄ᵇ` y `(x − 1)^k`, con factores observados que coinciden hasta varias cifras con ``(k-1)/k``,
  ``(k-1)/(k+1)`` y ``a_m``.
* **Newton modificado** y **Newton–Schröder** recuperan la curva parabólica hacia abajo (orden 2) en `f₄ᵇ`.
* **Artefacto vs. realidad en `Float64`:** Sobre `f₄(x) = (x-1)^3`, Newton–Schröder y Newton modificado convergen en **1 iteración**
  desde ``x_0 = 2`` porque ``u = f/f' = (x-1)/3`` es exactamente lineal; en la raíz triple genérica `f₄ᵇ`, ``u`` ya no es lineal y sí se observa
  el orden cuadrático genuino. Además, cuando un método converge progresivamente sobre `f₄ᵉˣᵖ` (como Newton o bisección), queda atrapado en el
  techo ``\sim \varepsilon_{64}^{1/3}\approx 6\times 10^{-6}`` impuesto por la cancelación al evaluar el polinomio expandido.

## Preguntas de reflexión — Sección IX

1. ¿Por qué `SchroederNewton` resuelve `f₄` en un paso pero necesita varias iteraciones en `f₄ᵇ`?
2. En `f₄ᵇ` con `Float64`, compare el error final de `ModifiedNewton(3)` y `SchroederNewton`: ¿cuál sufre más redondeo cerca de la raíz y por qué?
3. Si `k` es desconocida, ¿qué ventajas y desventajas tiene `SchroederNewton` frente a estimar la multiplicidad en línea o usar bisección cuando `k` es impar?
"""

# ╔═╡ e6a0a000-1111-4000-8000-000000000001
md"""
# Sección X. Experimento 6: Criterios de parada, residuo vs. error y falsos positivos/negativos

Contrastamos la **hipótesis H6**: un residuo pequeño ``|f(x_n)| < \text{tol}`` no garantiza un error pequeño
``|x_n - r|``. La relación entre ambos depende de ``|f'(r)|`` en raíces simples y de la multiplicidad ``k`` en
raíces múltiples. Analizamos aquí **falsos positivos** (detenerse creyendo haber convergido con error grande) y
**falsos negativos** (exigir una tolerancia por debajo del suelo de punto flotante).

Función: $(@bind s10_f Select(["f6" => "f₆ (raíz 10⁻⁸, f′=2·10⁻⁸)", "f4" => "f₄ (triple, f′=0)", "f1" => "f₁ (raíz ~1.41, f′≈2.83)"]; default = "f6")) &nbsp;&nbsp;
Tolerancia: $(@bind s10_tol Select(["1e-4" => "10⁻⁴", "1e-8" => "10⁻⁸", "1e-12" => "10⁻¹²", "1e-15" => "10⁻¹⁵", "1e-18" => "10⁻¹⁸"]; default = "1e-12")) &nbsp;&nbsp;
Criterio: $(@bind s10_rule Select(["tolf" => "Solo residuo |f(x)| < tol", "tolx" => "Solo paso |Δx| < tol", "tolrel" => "Paso relativo |Δx|/max(1,|x|) < tol", "combo" => "Combinado (residuo ∧ paso rel.)"]; default = "tolf"))
"""

# ╔═╡ e6a0a000-1111-4000-8000-000000000002
begin
    "Evalúa un criterio de parada (incluido el combinado `residuo ∧ paso relativo`) sobre `spec` en `Float64`."
    function eval_stop_criterion(spec::ProblemSpec, m::RootMethod, rkey::String, tol::Float64)
        if rkey == "combo"
            base = run_method(spec, m, Float64; rule = StopRule(maxiter = 80, detect_stagnation = true))
            stop_idx = length(base.x)
            est = base.status
            causa = base.reason
            for k in 2:length(base.x)
                fxk = abs(base.fx[k])
                dxk = abs(base.x[k] - base.x[k-1])
                relk = dxk / max(1.0, abs(base.x[k]))
                if fxk == 0 || (fxk < tol && relk < tol)
                    stop_idx = k
                    est = :converged
                    causa = fxk == 0 ? :exact_zero : :combined
                    break
                end
            end
            iters = stop_idx - 1
            xfin = base.x[stop_idx]
            fxfin = abs(base.fx[stop_idx])
            efin = base.err[stop_idx]
            erel = efin / base.rabs
            return (metodo = base.method, estado = "$(est) ($(causa))", iter = iters,
                    x_final = fmt(xfin; sig = 15), error_abs = efin, error_rel = erel, residuo = Float64(fxfin),
                    converged = (est === :converged))
        else
            rule = if rkey == "tolf"
                StopRule(tolf = tol, maxiter = 80, detect_stagnation = true)
            elseif rkey == "tolx"
                StopRule(tolx = tol, maxiter = 80, detect_stagnation = true)
            else
                StopRule(tolrel = tol, maxiter = 80, detect_stagnation = true)
            end
            r = run_method(spec, m, Float64; rule = rule)
            return (metodo = r.method, estado = "$(r.status) ($(r.reason))", iter = r.iters,
                    x_final = fmt(r.x[end]; sig = 15), error_abs = r.err[end],
                    error_rel = r.err[end] / r.rabs, residuo = Float64(abs(r.fx[end])),
                    converged = (r.status === :converged))
        end
    end

    "Etiqueta si la ejecución es correcta, falso positivo (converge con error relativo > 10·tol) o falso negativo (no converge pese a estar en el suelo de máquina)."
    function classify_stop(row, tol::Float64, rabs::Float64)
        floor_rel = 20 * eps(Float64) * max(1.0, rabs) / rabs
        if row.converged
            return row.error_rel > max(10 * tol, 1e-3) ? "⚠️ Falso positivo (error rel. alto)" : "✅ Correcto"
        else
            return row.error_rel <= max(floor_rel, 1e-14) ? "⚠️ Falso negativo (en suelo ε₆₄)" : "⏳ No alcanzó tol"
        end
    end
end

# ╔═╡ e6a0a000-1111-4000-8000-000000000003
begin
    let
        spec = SPECS[s10_f]
        tol = parse(Float64, s10_tol)
        meths = RootMethod[Bisection(), Newton(), Secant(), Halley()]
        rows = map(meths) do m
            ev = eval_stop_criterion(spec, m, s10_rule, tol)
            diag = classify_stop(ev, tol, Float64(abs(get_ref_root(spec))))
            (
                metodo = ev.metodo,
                estado = ev.estado,
                iter = ev.iter,
                error_abs = ev.error_abs,
                error_rel = ev.error_rel,
                residuo = ev.residuo,
                cociente_res_err = ev.error_abs > 0 ? ev.residuo / ev.error_abs : NaN,
                diagnostico = diag,
            )
        end
        DataFrame(rows)
    end
end

# ╔═╡ e6a0a000-1111-4000-8000-000000000004
begin
    let
        # Matriz fija de casos patológicos (falsos positivos y falsos negativos) en Float64
        cases = [
            ("Falso positivo por escala (f₆, solo residuo 10⁻¹²)", SPECS["f6"], Newton(), "tolf", 1e-12),
            ("Falso positivo por multiplicidad (f₄, solo residuo 10⁻¹²)", SPECS["f4"], Newton(), "tolf", 1e-12),
            ("Falso positivo por paso lento (f₄, solo paso Δx < 10⁻⁶)", SPECS["f4"], Newton(), "tolx", 1e-6),
            ("Falso negativo por tol imposible (f₁, residuo < 10⁻¹⁷)", SPECS["f1"], Newton(), "tolf", 1e-17),
            ("Criterio combinado en f₆ (tol = 10⁻¹²)", SPECS["f6"], Newton(), "combo", 1e-12),
        ]
        rows = map(cases) do (desc, sp, m, rk, tl)
            ev = eval_stop_criterion(sp, m, rk, tl)
            (
                caso = desc,
                estado = ev.estado,
                iter = ev.iter,
                error_abs = ev.error_abs,
                error_rel = ev.error_rel,
                residuo = ev.residuo,
                diagnostico = classify_stop(ev, tl, Float64(abs(get_ref_root(sp)))),
            )
        end
        DataFrame(rows)
    end
end

# ╔═╡ e6a0a000-1111-4000-8000-000000000005
begin
    let
        # Trayectoria log-log de residuo |f(xₙ)| frente a error |xₙ - r| para Newton en BigFloat (100 dígitos)
        rule = StopRule(maxiter = 45, detect_stagnation = true)
        plt = plot(; xscale = :log10, yscale = :log10, xlabel = "error absoluto |xₙ − r|",
                   ylabel = "residuo |f(xₙ)|", title = "Relación residuo vs. error en Newton (pendiente 1 vs pendiente 3)")
        for (i, sk) in enumerate(("f1", "f4", "f6"))
            sp = SPECS[sk]
            r = run_method(sp, Newton(), BigFloat; rule = rule)
            es = logsafe(r.err)
            fs = logsafe([abs(v) for v in r.fx])
            plot!(plt, es, fs; label = "$(sp.name) (k=$(sp.mult))", marker = :circle, markersize = 3, color = plot_color(i))
        end
        hline!(plt, [1e-12]; color = :black, linestyle = :dash, label = "umbral tolf = 10⁻¹²")
        plt
    end
end

# ╔═╡ e6a0a000-1111-4000-8000-000000000006
md"""
**Lectura de H6.**
* **Falsos positivos por escala (`f₆`):** Con `tolf = 10⁻¹²`, el criterio de residuo detiene a Newton en cuanto
  ``|x^2 - 10^{-16}| < 10^{-12}``, es decir, alrededor de ``x \approx 10^{-6}``: el error relativo frente a ``r=10^{-8}``
  es de alrededor de **100×** (¡10 000 %!), pese a que el programa reportó `:converged`.
* **Falsos positivos por multiplicidad (`f₄`):** Para ``f_4(x)=(x-1)^3``, exigir ``|f(x)|<10^{-12}`` solo garantiza
  ``|x-1| < 10^{-4}`` (un error ``10^8`` veces mayor que la tolerancia). Y exigir ``|\Delta x| < 10^{-6}`` detiene a
  Newton cuando el error todavía es ``\approx 3|\Delta x|`` (y sería aún peor si ``k`` fuese mayor o si la convergencia fuese lineal lenta).
* **Falsos negativos (`f₁`, `tol = 10⁻¹⁷`):** Como ningún `Float64` acerca ``x^2 - 2`` a menos de ``\sim 4{,}44\times 10^{-16}``,
  una tolerancia por debajo del suelo de máquina nunca se satisface y el algoritmo termina como `:stagnated` aunque
  haya encontrado el mejor flotante representable.

## Preguntas de reflexión — Sección X

1. En `f₆`, ¿por qué el criterio combinado (`|f| < 10⁻¹²` y `|Δx|/max(1,|x|) < 10⁻¹²`) resuelve el falso positivo de `tolf`, y qué pasaría si la raíz fuera ``10^{-15}``?
2. ¿Por qué en la gráfica log-log de residuo frente a error la curva de `f₄` tiene pendiente 3 mientras `f₁` y `f₆` tienen pendiente 1?
3. Si usted diseña una biblioteca numérica de propósito general sin conocer `r` de antemano, ¿qué criterio de parada por defecto implementaría y qué advertencias devolvería al usuario?
"""

# ╔═╡ e7a0b000-1111-4000-8000-000000000001
md"""
# Sección XI. Discusión general

Volvemos ahora a la pregunta central que abrió la investigación:

> **¿Un método con mayor orden de convergencia es necesariamente más eficiente y preciso en aritmética de punto flotante?**

La evidencia experimental acumulada en las Secciones V–X muestra que la respuesta es **no**, y permite descomponer
la brecha entre la teoría asintótica y el comportamiento real en cuatro ejes independientes:

1. **Precisión alcanzable (Experimentos 2 y 5).** En aritmética de punto flotante (`Float32` y `Float64`), el orden ``p``
   determina *cuántas iteraciones* tarda el algoritmo en alcanzar el suelo de redondeo, pero **no puede bajar ese suelo**.
   En ``f_1``, Newton (``p=2``), Halley (``p=3``) y Shamanskii llegan al mismo entorno ``\sim \varepsilon_{\text{mach}}\lvert r\rvert``
   (y ningún `Float64` logra ``f_1(x)=0``). Cuando además hay cancelación en la evaluación (``f_4^{\exp}``) o en
   derivadas aproximadas (`NewtonFD` con paso demasiado pequeño), el suelo efectivo sube a ``\varepsilon^{1/3}`` o ``\sqrt{\varepsilon}``,
   sin que un orden mayor sirva para perforarlo.
2. **Costo computacional real (Experimento 4).** Contar iteraciones favorece artificialmente a los métodos de orden alto.
   En cuanto el costo de ``f'`` o ``f''`` supera el de ``f``, el índice de eficiencia ``\mathrm{EI}=p^{1/\theta}``
   y el costo ponderado invierten el ordenamiento: la **secante** (1 evaluación de ``f`` por paso, orden ``1{,}618``) y
   **Shamanskii** con ``m \ge 2`` (amortizando la derivada) superan a Newton y a Halley en costo total y, con derivadas
   costosas, también en tiempo de ejecución.
3. **Robustez y dependencia del dato inicial (Experimento 3).** Las garantías clásicas de orden ``p \ge 2`` son estrictamente
   **locales**. Lejos de la raíz, los mapas de cuencas exhiben zonas de divergencia, ciclos y fallos en extremos locales
   donde los métodos de orden alto no dominan a los de orden menor. Más aún, ``f_5(x)=e^x-10`` demuestra que un teorema
   global verdadero en ``\mathbb{R}`` (Newton para funciones crecientes y convexas) falla en la primera iteración en `Float64`
   por desbordamiento desde ``x_0 = -5``, mientras que las variantes estabilizadas de Steffensen (`tanh`, `clip`) amplían
   drásticamente la cuenca sin sacrificar el orden 2 local.
4. **Multiplicidad y criterio de parada (Experimentos 5 y 6).** Si ``f'(r)=0``, los métodos abiertos estándar degradan a
   convergencia lineal, y un criterio basado solo en ``|f(x_n)| < \text{tol}`` genera **falsos positivos** severos cuando
   ``|f'(r)|`` es muy pequeño (``f_6``) o nulo (``f_4``), mientras que tolerancias por debajo de ``\varepsilon_{\text{mach}}``
   producen **falsos negativos** por estancamiento inevitable.

## XI.1 Guía práctica de selección de método

| Escenario | Método recomendado | Razón respaldada por la evidencia |
|:--|:--|:--|
| Se dispone de corchete con cambio de signo y la prioridad es **garantía global** | **Bisección** (o híbrido bisección + Newton/secante) | Única convergencia global garantizada sin derivadas (Exp. 1 y 3) |
| ``f'`` es barata y analítica, raíz simple, buen ``x_0`` | **Newton** | Orden 2 óptimo (Kung–Traub), menor sobrecarga que Halley (Exp. 1 y 4) |
| ``f'`` no está disponible o es cara frente a ``f`` | **Secante** (o **Steffensen estabilizado** sin memoria) | Secante logra ``\mathrm{EI}\approx 1{,}618`` con 1 `f`/paso; `tanh`/`clip` evitan explosiones lejos de ``r`` (Exp. 3 y 4) |
| ``f'`` (o jacobiano) es mucho más cara que ``f`` | **Shamanskii** con ``m \ge 2`` según ``w_1`` | Reutiliza ``f'`` y reduce el costo ponderado y temporal frente a Newton (Exp. 4) |
| ``f''`` es trivial/gratuita y se busca máxima velocidad local en alta precisión | **Halley** | Orden 3; en `Float64` rara vez compensa el costo adicional de ``f''`` (Exp. 2 y 4) |
| Raíz de multiplicidad ``k \ge 2`` conocida | **Newton modificado** (``x - k f/f'``) | Recupera orden 2 sin sufrir la cancelación extra de ``f''`` (Exp. 5) |
| Raíz múltiple con ``k`` desconocida | **Newton–Schröder** (con cautela cerca de ``r``) | Recupera orden 2 en raíces genéricas como ``f_4^b``, pero amplifica redondeo en ``f/f'`` (Exp. 5) |
| Criterio de parada en código de producción | **Combinado**: paso relativo ``\land`` residuo + límite de estancamiento | Evita falsos positivos por escala (``f_6``) o multiplicidad (``f_4``) y detecta suelo de máquina (Exp. 6) |

## XI.2 Alcance y limitaciones

* Todos los experimentos se realizan sobre ecuaciones escalares 1D; en sistemas ``\mathbb{R}^d \to \mathbb{R}^d`` (donde factorizar
  el jacobiano cuesta ``O(d^3)``) la ventaja de Shamanskii y métodos cuasi-Newton es aún más pronunciada que la mostrada aquí.
* Los costos relativos ``w_1, w_2`` exploran un rango paramétrico y los tiempos con `BenchmarkTools` dependen del hardware y del compilador.
* La referencia `BigFloat` de 1200 bits (~360 dígitos) es finita, aunque supera en más de 250 órdenes de magnitud la precisión de los experimentos.
"""

# ╔═╡ e8a0c000-1111-4000-8000-000000000001
md"""
# Sección XII. Conclusiones y verificación automática de hipótesis

La siguiente celda evalúa de forma **automática y en vivo** las siete hipótesis **H1–H7** formuladas en la Sección I.4,
contrastando cada afirmación directamente contra los cálculos ejecutados por el motor del cuadernillo.
"""

# ╔═╡ e8a0c000-1111-4000-8000-000000000002
h_verificacion = let
    # H1: Orden observado y constantes en BigFloat (100 dígitos) sobre f₁
    sp1 = SPECS["f1"]
    p1_big = with_precision(BigFloat; digits = 100) do
        make_problem(sp1, BigFloat)
    end
    r_h1 = StopRule(maxiter = 40, detect_stagnation = true)
    h1_meths = RootMethod[Secant(), Newton(), Steffensen(:identity), Halley(), Shamanskii(2)]
    h1_ok = true
    h1_max_dp = 0.0
    h1_max_dl = 0.0
    for m in h1_meths
        res = run_method(sp1, m, BigFloat; rule = r_h1)
        pobs = order_summary(res).p_last
        pth = theory_order(m)
        lobs = observed_constant(res, pth)
        lth = theory_constant(m, p1_big)
        h1_max_dp = max(h1_max_dp, abs(pobs - pth))
        h1_max_dl = max(h1_max_dl, abs(lobs - lth) / lth)
        h1_ok &= (abs(pobs - pth) < 0.05 && abs(lobs - lth) / lth < 0.02)
    end

    # H2: En Float64 sobre f₁, Halley (p=3) no mejora el suelo de error respecto a Newton (p=2) y ambos están en O(ε₆₄)
    rn64 = run_method(sp1, Newton(), Float64; rule = StopRule(maxiter = 40))
    rh64 = run_method(sp1, Halley(), Float64; rule = StopRule(maxiter = 40))
    rs64 = run_method(sp1, Steffensen(:identity), Float64; rule = StopRule(maxiter = 40))
    suelo_f1 = 4 * eps(Float64) * sp1.roots[1]
    h2_ok = (rn64.err[end] < suelo_f1 && rh64.err[end] < suelo_f1 && rh64.err[end] >= rn64.err[end] * 0.5)

    # H3: En f₃ con w₁=4, w₂=6, el mejor método por costo total hace más iteraciones que Halley pero menos costo
    sp3 = SPECS["f3"]
    r_h3 = StopRule(tolerr = 1e-12, maxiter = 60, detect_stagnation = true)
    rc3 = run_method(sp3, Secant(), Float64; rule = r_h3)
    rn3 = run_method(sp3, Newton(), Float64; rule = r_h3)
    rh3 = run_method(sp3, Halley(), Float64; rule = r_h3)
    rsh3 = run_method(sp3, Shamanskii(3), Float64; rule = r_h3)
    c_sec = total_cost(rc3; w1 = 4.0, w2 = 6.0)
    c_new = total_cost(rn3; w1 = 4.0, w2 = 6.0)
    c_hal = total_cost(rh3; w1 = 4.0, w2 = 6.0)
    c_sh3 = total_cost(rsh3; w1 = 4.0, w2 = 6.0)
    h3_ok = (rh3.iters <= rc3.iters) && (c_sec < c_hal) && (c_sh3 < c_new)

    # H4: En f₂ sobre [-3, 3], la tasa de convergencia no crece monótonamente con el orden (Newton/Secante vs Halley/Steffensen)
    bs2 = basin_sweep(SPECS["f2"], Float64, 121)
    conv_map = Dict(bs2.summary.metodo[i] => bs2.summary.conv_total_pct[i] for i in 1:nrow(bs2.summary))
    h4_ok = (conv_map["Halley"] < conv_map["Newton"] || conv_map["Steffensen"] < conv_map["Secante"])

    # H5: Raíces múltiples: factores lineales en f₄ (k=3, BigFloat) y recuperación cuadrática en f₄ᵇ
    sp4 = SPECS["f4"]
    sp4b = SPECS["f4b"]
    r_h5 = StopRule(maxiter = 50, detect_stagnation = true)
    f_n4 = linear_factor(run_method(sp4, Newton(), BigFloat; rule = r_h5))
    f_s4 = linear_factor(run_method(sp4, Steffensen(:identity), BigFloat; rule = r_h5))
    f_h4 = linear_factor(run_method(sp4, Halley(), BigFloat; rule = r_h5))
    f_m4 = linear_factor(run_method(sp4, Shamanskii(2), BigFloat; rule = r_h5))
    p_mod4b = order_summary(run_method(sp4b, ModifiedNewton(3), BigFloat; rule = r_h5)).p_last
    p_sch4b = order_summary(run_method(sp4b, SchroederNewton(), BigFloat; rule = r_h5)).p_last
    h5_ok = (abs(f_n4 - 2 / 3) < 0.02 && abs(f_s4 - 2 / 3) < 0.02 &&
             abs(f_h4 - 0.5) < 0.02 && abs(f_m4 - shamanskii_linear_factor(3, 2)) < 0.02 &&
             abs(p_mod4b - 2.0) < 0.05 && abs(p_sch4b - 2.0) < 0.05)

    # H6: Falso positivo en f₆ con tolf = 1e-12 (converge reportado pero error relativo > 10)
    ev6 = eval_stop_criterion(SPECS["f6"], Newton(), "tolf", 1e-12)
    h6_ok = ev6.converged && (ev6.error_rel > 10.0)

    # H7: Curva en V en diferencias finitas (f₃) y cancelación en f₄ᵉˣᵖ respecto a f₄ (Newton)
    sw_f3 = fd_error_sweep(SPECS["f3"], Float64, [1.1, 1.3, 1.7, 2.1, 2.4], -16.0:0.5:-1.0)
    min_fwd, idx_fwd = findmin(replace(sw_f3.fwd, NaN => Inf))
    min_cen, idx_cen = findmin(replace(sw_f3.cen, NaN => Inf))
    r_f4_64 = run_method(SPECS["f4"], Newton(), Float64; rule = StopRule(maxiter = 100))
    r_f4e_64 = run_method(SPECS["f4exp"], Newton(), Float64; rule = StopRule(maxiter = 100))
    h7_ok = (1e-10 <= sw_f3.h[idx_fwd] <= 1e-6) && (1e-7 <= sw_f3.h[idx_cen] <= 1e-4) &&
            (r_f4e_64.err[end] > 100 * max(r_f4_64.err[end], 1e-16))

    DataFrame([
        (hipotesis = "H1 · Orden y constantes en BigFloat (f₁)",
         evidencia_medida = "máx |Δp| = $(@sprintf("%.2e", h1_max_dp)); máx err_rel(λ) = $(@sprintf("%.2e", h1_max_dl))",
         resultado = h1_ok ? "✅ Confirmada" : "❌ Refutada"),
        (hipotesis = "H2 · Suelo de máquina en Float64 (f₁)",
         evidencia_medida = "err Newton = $(@sprintf("%.2e", rn64.err[end])), Halley = $(@sprintf("%.2e", rh64.err[end])), Steffensen = $(@sprintf("%.2e", rs64.err[end]))",
         resultado = h2_ok ? "✅ Confirmada" : "❌ Refutada"),
        (hipotesis = "H3 · Ranking costo vs iteraciones (f₃, w₁=4, w₂=6)",
         evidencia_medida = "iter Halley=$(rh3.iters) (costo=$(c_hal)) vs Secante iter=$(rc3.iters) (costo=$(c_sec)), Sham(3) costo=$(c_sh3)",
         resultado = h3_ok ? "✅ Confirmada" : "❌ Refutada"),
        (hipotesis = "H4 · Cuenca independiente del orden (f₂ en [-3,3])",
         evidencia_medida = "conv: Secante=$(conv_map["Secante"])%, Newton=$(conv_map["Newton"])%, Halley=$(conv_map["Halley"])%, Steffensen=$(conv_map["Steffensen"])%",
         resultado = h4_ok ? "✅ Confirmada" : "❌ Refutada"),
        (hipotesis = "H5 · Raíces múltiples k=3 y recuperación de orden 2",
         evidencia_medida = "factores obs: N=$(@sprintf("%.3f", f_n4)), H=$(@sprintf("%.3f", f_h4)), Sh2=$(@sprintf("%.3f", f_m4)); p(ModN)=$(@sprintf("%.3f", p_mod4b)), p(Sch)=$(@sprintf("%.3f", p_sch4b))",
         resultado = h5_ok ? "✅ Confirmada" : "❌ Refutada"),
        (hipotesis = "H6 · Falso positivo de residuo en f₆ (tolf=10⁻¹²)",
         evidencia_medida = "estado=$(ev6.estado), error_rel = $(@sprintf("%.1f", ev6.error_rel))×",
         resultado = h6_ok ? "✅ Confirmada" : "❌ Refutada"),
        (hipotesis = "H7 · Paso óptimo h* en dif. finitas y cancelación en f₄ᵉˣᵖ",
         evidencia_medida = "h*_fwd=$(@sprintf("%.0e", sw_f3.h[idx_fwd])) (err=$(@sprintf("%.1e", min_fwd))), h*_cen=$(@sprintf("%.0e", sw_f3.h[idx_cen])); err(f₄ᵉˣᵖ)=$(@sprintf("%.1e", r_f4e_64.err[end]))",
         resultado = h7_ok ? "✅ Confirmada" : "❌ Refutada"),
    ])
end

# ╔═╡ e8a0c000-1111-4000-8000-000000000003
Markdown.parse("""
### Síntesis final

Las $(nrow(h_verificacion)) hipótesis experimentales quedan verificadas automáticamente sobre las ejecuciones de este
cuadernillo ($(count(==("✅ Confirmada"), h_verificacion.resultado)) de $(nrow(h_verificacion)) confirmadas).
El patrón que emerge es nítido:

1. **El orden asintótico ``p`` describe la velocidad local en aritmética ideal**, no la precisión final ni el costo total.
2. **En punto flotante (`Float32` y `Float64`), el formato fija el suelo de precisión** y la formulación algebraica determina
   si la cancelación levanta un techo aún más alto (como ``\\varepsilon^{1/3}`` en ``f_4^{\\exp}`` o ``\\sqrt{\\varepsilon}`` en
   diferencias finitas).
3. **La eficiencia real es un equilibrio entre evaluaciones, estabilidad global y criterio de parada**: elegir el método más
   rápido asintóticamente (como Halley) sin ponderar el costo de las derivadas, la amplitud de la cuenca o la multiplicidad de
   la raíz conduce a algoritmos más caros y menos fiables que alternativas de orden menor o igual como la secante, Shamanskii o
   Steffensen estabilizado.
""")

# ╔═╡ e9a0d000-1111-4000-8000-000000000001
md"""
# Sección XIII. Referencias

Bindel, D. (2026). *Numerical Analysis (CS 4220 / MATH 4260)* [Notas de curso]. Cornell University.

Gander, W. (1985). On Halley’s iteration method. *The American Mathematical Monthly*, *92*(2), 131–134.

Halley, E. (1694). Methodus nova accurata & facilis inveniendi radices aequationum quarumcumque generaliter, sine praevia reductione. *Philosophical Transactions of the Royal Society of London*, *18*(210), 136–148.

IEEE. (2019). *IEEE Standard for Floating-Point Arithmetic* (IEEE Std 754-2019). Institute of Electrical and Electronics Engineers.

Kelley, C. T. (1995). *Iterative Methods for Linear and Nonlinear Equations*. Society for Industrial and Applied Mathematics.

Kincaid, D., & Cheney, W. (2009). *Numerical Analysis: Mathematics of Scientific Computing* (3.ª ed.). American Mathematical Society.

Kung, H. T., & Traub, J. F. (1974). Optimal order of one-point and multipoint iteration. *Journal of the ACM*, *21*(4), 643–651.

Press, W. H., Teukolsky, S. A., Vetterling, W. T., & Flannery, B. P. (2007). *Numerical Recipes: The Art of Scientific Computing* (3.ª ed.). Cambridge University Press.

Scavo, T. R., & Thoo, J. B. (1995). On the geometry of Halley’s method. *The American Mathematical Monthly*, *102*(5), 417–426.

Shamanskii, V. E. (1967). A modification of Newton’s method. *Ukrainian Mathematical Journal*, *19*(1), 118–122.

Steffensen, J. F. (1933). Remarks on iteration. *Scandinavian Actuarial Journal*, *1933*(1), 64–72.

Temme, N. M. (2010). Numerical methods. En F. W. J. Olver, D. W. Lozier, R. F. Boisvert, & C. W. Clark (Eds.), *NIST Handbook of Mathematical Functions* (pp. 71–95). Cambridge University Press.

Traub, J. F. (1964). *Iterative Methods for the Solution of Equations*. Prentice-Hall.

Wagemakers, A., & Periwal, V. (2025). *Efficient and stable derivative-free Steffensen algorithm for root finding* (arXiv:2503.10402). arXiv.
"""

# ╔═╡ Cell order:
# ╟─7fb868bf-b975-55ca-bfb7-0ce32723ac68
# ╟─a0dd9571-0a4f-5692-8e8a-95c6ca6d4a66
# ╠═57c14583-41d3-5781-8e76-a7dfed51b7d0
# ╠═8642440d-8022-5a8a-ab39-767ca5b09db6
# ╟─67209673-28dd-554e-867a-902201c11c3c
# ╟─9fc84bb5-a750-5fd8-a392-1f33d4ac5a6e
# ╟─d7514a77-167d-511d-a214-6370c259a1b5
# ╟─4faf3173-dd93-5ef7-9c93-d479280d79ab
# ╟─96b21c1d-8110-57a1-8cd1-60557e01e528
# ╠═cae0c5dc-e186-5879-9c51-2890510a20fb
# ╟─b11f8edf-2aa9-5bf3-b62c-5e0443e52032
# ╟─ea324a87-c5f1-53e1-a609-3ab12dc62aad
# ╠═6462a29b-c25e-553a-86b6-34ecb6d647fa
# ╟─50bd0cd9-462d-52b4-a3bd-fc05f49f90af
# ╟─52fa05c7-e4cf-53c3-9332-fa5166182646
# ╠═ecb3b0fa-d252-5549-8798-394b8839e2a4
# ╟─f1d1222f-cdbf-5234-a262-abce08c7473c
# ╟─19a6b7c5-96fb-5736-b2b1-3a1886a99be6
# ╠═8c0fb5df-cd52-53c8-b1ab-2028725d7cef
# ╟─5ff88b82-ddfa-5121-a286-f3005ab0e962
# ╟─e964c82d-21a2-591f-b42a-60ee8f764460
# ╠═5755d43b-18c1-525a-9b46-be6bc5d35f2e
# ╟─7105ba86-fd84-5cad-ad09-d0659258078c
# ╟─29024320-7341-509b-ad97-0682c9a4003a
# ╠═3a8e7427-5617-5dd6-be37-afb2f020dc6f
# ╟─8cf87e88-8355-57c4-b2b9-d477b061df65
# ╟─a9766668-432a-582d-8fad-9333c54529e9
# ╠═cf3efad7-039e-5516-8eaa-a92f9f092c83
# ╟─8793f900-e9de-59b8-acad-efefd53b1cea
# ╟─1fd6a525-71d1-5148-abdb-c87b47cc0d4b
# ╠═19bd76b2-ef70-5b30-b704-252f65985c3a
# ╟─082a1324-c35f-560d-bc0e-9119e374c147
# ╠═5e8b0c2e-d6ce-5e1b-98b4-a292622c9733
# ╟─4ac692c3-af77-5f4a-9310-5855367a95e0
# ╠═6b3f87a0-9688-591f-a9cb-91a596b7cf78
# ╠═1bf721b7-393f-50e2-8738-85ffb54cd8ac
# ╟─1d20cade-ac31-53f4-a091-a990c02aa421
# ╟─128bbb43-05ed-5098-a1bc-472c51668b67
# ╠═9f23db8e-3727-5a1e-837c-2e9246f7fdd7
# ╠═43db0e9a-08a8-536b-9463-8e8f496477ac
# ╟─498555ef-ecb0-5511-b8d6-1f9973428c75
# ╠═ea01108a-db90-52bb-8df3-d0d108e038ec
# ╟─f7ee6d93-b24c-56ce-b4a2-6c61d6a9f89f
# ╠═d27f26c5-d6cd-57f8-b503-c3cace536e50
# ╠═302e1d7e-9cb1-5160-903f-c17d066a618c
# ╠═193c78d7-9284-5792-b456-47cdfc832307
# ╠═969e7efc-f0f4-507d-9d4a-ddecf39195a5
# ╠═35f0dc42-7107-5d02-b8ac-fc29cf1d481b
# ╠═bd6a4915-dff7-595f-b964-6fc30193019e
# ╟─87b74a32-9ee1-5623-91f1-fcccc7846eef
# ╠═dde068ba-21db-5abf-9a11-1b7fc1dd58a6
# ╟─d2ab445a-81a6-50ff-8905-d778bd20c209
# ╠═74149064-8479-5258-9897-aa946e1be673
# ╠═90f35680-e755-5ae7-ba74-c32319f1e433
# ╟─ee44c745-ac18-5f39-91d6-91d0be257636
# ╟─e316b869-0bfd-5ad1-a0c9-45593e263ff1
# ╠═ea368e36-ec47-5257-852c-eface3500f1b
# ╟─1f5a20b6-6fb9-5e76-9e42-85c1c92cef5f
# ╠═230f7a84-7970-5c01-baae-18a781d7b331
# ╠═46f13bf9-1676-5fdd-a5d0-9abd73eb5d12
# ╠═0022236f-1e89-5128-b21a-1eb1e9c6a6b2
# ╟─247d7c1e-f1d8-5f9d-bfd6-be72ffc083c0
# ╟─73164103-90fd-5e6f-93a8-e115180e9e79
# ╠═29246b94-770d-587d-9b46-3aadc1daa0a4
# ╟─960d53ef-21ae-59eb-b912-74e2743d1d06
# ╠═d19d03d6-0c99-507e-8957-b208450f56c8
# ╟─92d754fb-8f9d-5d68-8d69-6a08d851d988
# ╠═bb69f550-96c0-588a-88a3-9d7fd47e1c46
# ╟─9fa8b436-9f5b-5d51-98e6-8ef471487c5a
# ╟─e1a05000-1111-4000-8000-000000000001
# ╠═e1a05000-1111-4000-8000-000000000002
# ╠═e1a05000-1111-4000-8000-000000000003
# ╠═e1a05000-1111-4000-8000-000000000004
# ╠═e1a05000-1111-4000-8000-000000000005
# ╟─e1a05000-1111-4000-8000-000000000006
# ╟─e2a06000-1111-4000-8000-000000000001
# ╠═e2a06000-1111-4000-8000-000000000002
# ╠═e2a06000-1111-4000-8000-000000000003
# ╠═e2a06000-1111-4000-8000-000000000004
# ╠═e2a06000-1111-4000-8000-000000000005
# ╠═e2a06000-1111-4000-8000-000000000006
# ╟─e2a06000-1111-4000-8000-000000000007
# ╟─e3a07000-1111-4000-8000-000000000001
# ╠═e3a07000-1111-4000-8000-000000000002
# ╠═e3a07000-1111-4000-8000-000000000003
# ╠═e3a07000-1111-4000-8000-000000000004
# ╠═e3a07000-1111-4000-8000-000000000005
# ╟─e3a07000-1111-4000-8000-000000000006
# ╟─e4a08000-1111-4000-8000-000000000001
# ╠═e4a08000-1111-4000-8000-000000000002
# ╠═e4a08000-1111-4000-8000-000000000003
# ╠═e4a08000-1111-4000-8000-000000000004
# ╠═e4a08000-1111-4000-8000-000000000005
# ╠═e4a08000-1111-4000-8000-000000000006
# ╟─e4a08000-1111-4000-8000-000000000007
# ╟─e5a09000-1111-4000-8000-000000000001
# ╠═e5a09000-1111-4000-8000-000000000002
# ╠═e5a09000-1111-4000-8000-000000000003
# ╠═e5a09000-1111-4000-8000-000000000004
# ╠═e5a09000-1111-4000-8000-000000000005
# ╠═e5a09000-1111-4000-8000-000000000006
# ╟─e5a09000-1111-4000-8000-000000000007
# ╟─e6a0a000-1111-4000-8000-000000000001
# ╠═e6a0a000-1111-4000-8000-000000000002
# ╠═e6a0a000-1111-4000-8000-000000000003
# ╠═e6a0a000-1111-4000-8000-000000000004
# ╠═e6a0a000-1111-4000-8000-000000000005
# ╟─e6a0a000-1111-4000-8000-000000000006
# ╟─e7a0b000-1111-4000-8000-000000000001
# ╟─e8a0c000-1111-4000-8000-000000000001
# ╠═e8a0c000-1111-4000-8000-000000000002
# ╟─e8a0c000-1111-4000-8000-000000000003
# ╟─e9a0d000-1111-4000-8000-000000000001
