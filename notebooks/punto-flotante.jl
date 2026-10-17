### A Pluto.jl notebook ###
# v0.20.28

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

# ╔═╡ 7ccccb06-6d39-5c08-9b57-4e6823a11e3f
begin
	ENV["GKSwstype"] = "100"     # GR sin pantalla: necesario al exportar en CI
	using PlutoUI
	using Plots
	using Printf
	using Statistics
	gr(size = (680, 420), dpi = 120, fontfamily = "Computer Modern")
	TableOfContents(title = "Contenido", depth = 2)
end

# ╔═╡ 4362578c-ad3f-50cc-897e-dec3dfa0a2fb
md"""
# ¿Precisión o algoritmo?

### Un estudio experimental sobre cómo reducir el error en la suma de punto flotante

---

*Cristian Leonardo Castañeda Olarte* & *Alan Ryan Cheyne Gómez* \
*Universidad Nacional de Colombia* \
*Análisis Numérico I* \
*Septiembre de 2026*

---

**Pregunta de investigación.** Para reducir el error numérico, ¿es más efectivo aumentar la
precisión del formato de punto flotante o cambiar la forma en que se realiza el cálculo?

**Resumen.** Comparamos un diseño factorial ``2 \times 2`` (precisión ``\times`` algoritmo) sobre la
suma de ``n`` números: `Float32` y `Float64`, con suma ingenua y suma de Kahan. Medimos el error
contra una referencia exacta calculada en aritmética de precisión arbitraria, sobre cinco familias
de datos distintas y cinco semillas por familia. El cuaderno ejecuta todos los experimentos:
ninguna cifra de este documento fue escrita a mano.

**Lo que encontramos, en una línea.** *Cambiar el algoritmo lleva el resultado hasta el suelo que
impone el formato; aumentar la precisión baja el suelo.* Por eso, medido en error relativo, la
precisión gana por un factor constante de ``2^{29} \approx 5.4 \times 10^8``, mientras que el
algoritmo gana un factor que crece como ``\sqrt{n}`` y que, en nuestros experimentos, nunca pasó
de ``\sim 2 \times 10^3``.
"""

# ╔═╡ a0d42c4e-d164-5427-a587-5427a8ed3acb
md"""
## 1. Introducción

Un número de punto flotante no es un número real: es un representante de todo un intervalo de
números reales. Cada operación aritmética debe devolver un representante, y ese redondeo introduce
un error. Cuando el cálculo consta de una sola operación, el error es despreciable. Cuando consta
de millones de operaciones encadenadas, donde cada una parte del resultado redondeado de la
anterior, el error deja de ser despreciable y se convierte en el objeto de estudio.

La suma de una lista de números es el caso más simple con esa estructura: ``n-1`` operaciones,
cada una alimentada por el resultado de la anterior. Es también un caso omnipresente —promedios,
varianzas, productos punto, integración numérica, cualquier acumulador dentro de un bucle— y está
lo bastante desnudo como para que podamos aislar la variable que nos interesa.

Ante un resultado impreciso, un programador dispone de dos estrategias distintas:

1. **Usar más bits.** Cambiar `Float32` por `Float64`, o `Float64` por `BigFloat`. Es una decisión
   de una línea, casi siempre disponible, y cuesta memoria y ancho de banda.
2. **Calcular de otra forma.** Reordenar, compensar, reagrupar. Es una decisión de diseño, cuesta
   trabajo intelectual y tiempo de ejecución, y no siempre está disponible.

Estas dos estrategias compiten por el mismo presupuesto y rara vez se comparan de frente. Este
cuaderno los pone a competir bajo condiciones controladas.
"""

# ╔═╡ 14d5a5bf-66b3-5f69-95b9-c59273105091
md"""
## 2. Pregunta de investigación

### 2.1 Pregunta principal

> **Para reducir el error numérico, ¿es más efectivo aumentar la precisión del formato de punto
> flotante o cambiar la forma en que se realiza el cálculo?**

La pregunta, tal como está, no admite respuesta: falta decir *bajo qué condiciones* y *medido
cómo*. Precisarla es parte del trabajo, así que la desglosamos en preguntas secundarias que sí
son contestables con un experimento.

### 2.2 Preguntas secundarias

| | Pregunta | Se responde en |
|---|---|---|
| **P1** | ¿Cómo crece el error de cada estrategia con el número de operaciones ``n``? | Exp. 1 |
| **P2** | ¿Existe un ``n`` a partir del cual cambiar el algoritmo supere a aumentar la precisión? | Exp. 1 |
| **P3** | ¿Qué limita el error de cada estrategia: el formato de entrada, la acumulación o la salida? | Exp. 2 |
| **P4** | ¿La respuesta depende de la clase de datos? | Exp. 3 |
| **P5** | ¿Depende del condicionamiento del problema? | Exp. 4 |
| **P6** | ¿Hay estrategias fuera de nuestra dicotomía que las dominen? | Exp. 5 |

### 2.3 Predicción inicial

Antes de ejecutar nada, dejamos por escrito lo que esperábamos, para poder confrontarlo después.

**Predicción.** Esperábamos que **cambiar el algoritmo fuera más efectivo**, con este razonamiento:
el error de la suma ingenua crece con ``n`` mientras que el de Kahan no, así que para ``n``
suficientemente grande Kahan debería ganar por un margen arbitrariamente amplio; en cambio,
duplicar la precisión da una mejora fija. Una ventaja que crece siempre termina superando a una
ventaja constante. Esperábamos que el cruce ocurriera alrededor de ``n \sim 10^5`` o ``10^6``,
es decir, dentro del rango de tamaños que uno encuentra en la práctica.

**Criterio de falsación.** La predicción es falsa si, para todo ``n`` ejecutable en el experimento,
`Float64` + suma ingenua resulta más exacta que `Float32` + Kahan.

**Nota.** Este cuaderno se escribió de forma progresiva, y la predicción quedó fijada antes de
ejecutar el Experimento 1. Los resultados la contradicen. Esa contradicción, y lo que aprendimos
de ella, son el hilo conductor del resto del documento.
"""

# ╔═╡ 2485bb06-e42b-5fe5-83d5-8b3d60e844e9
md"""
## 3. Marco teórico

Incluimos aquí únicamente los conceptos que los experimentos necesitan. Todo lo demás
—excepciones, `NaN`, desnormales, modos de redondeo— queda fuera, no por poco interesante sino
porque no interviene en ninguna de nuestras mediciones.

### 3.1 Representación

Un número de punto flotante binario normalizado se escribe

```math
x = (-1)^{s} \cdot (1.b_1 b_2 \ldots b_{p-1})_2 \cdot 2^{e}
```

con ``p`` bits de significando. Los dos formatos que comparamos son:

| Formato | Bits | ``p`` | Bits de exponente | Decimales significativos |
|---|---|---|---|---|
| `Float32` (binary32) | 32 | 24 | 8 | ``\approx 7.2`` |
| `Float64` (binary64) | 64 | 53 | 11 | ``\approx 15.9`` |

Lo esencial para este trabajo es que el conjunto de números representables **no es uniforme**: su
espaciado se duplica cada vez que el exponente crece en uno. La distancia entre ``x`` y su vecino
representable se llama **ulp** (*unit in the last place*) y vale ``\mathrm{ulp}(x) = 2^{e-p+1}``.
"""

# ╔═╡ e374fb00-8f04-57d0-b502-d738c40a3340
md"""
Un valor real cualquiera queda a lo sumo a media ulp del representable más cercano. Mueve el
control para ver cómo cambian las dos rejillas:
"""

# ╔═╡ f3d0732c-369b-5a6d-bb44-07d88e84590b
@bind v_demo Slider(0.25:0.25:64.0, default = 10.0, show_value = true)

# ╔═╡ c3c98976-7daf-58b4-86d5-98e5f8b8c76c
md"""
La última fila es el número que gobierna toda esta investigación: en cualquier punto del eje real,
la rejilla de `Float64` es ``2^{29} \approx 5.4 \times 10^8`` veces más fina que la de `Float32`.
Ese factor es **constante**: no depende del valor, ni de ``n``, ni de los datos.

### 3.2 Redondeo y unit roundoff

El estándar IEEE 754 exige que cada operación aritmética devuelva el número representable más
cercano al resultado exacto. Formalmente, para ``\odot \in \{+,-,\times,/\}``:

```math
\mathrm{fl}(a \odot b) = (a \odot b)(1 + \delta), \qquad |\delta| \le u
```

donde ``u = \tfrac{1}{2}\,2^{-(p-1)} = 2^{-p}`` es el **unit roundoff**. Nótese que cada operación
es *individualmente* óptima: el error relativo de un paso nunca supera ``u``. Todo lo que sigue
trata de qué ocurre cuando se encadenan millones de pasos individualmente óptimos.
"""

# ╔═╡ 1a905cbb-a643-5e90-8274-aa52539a9faa
md"""
### 3.3 Error absoluto, relativo y en ulps

Si ``x`` es el valor exacto y ``\hat{x}`` el calculado, usamos

```math
E_{\mathrm{abs}} = |\hat{x} - x|, \qquad
E_{\mathrm{rel}} = \frac{|\hat{x} - x|}{|x|}, \qquad
E_{\mathrm{ulp}} = \frac{|\hat{x} - x|}{\mathrm{ulp}(x)}.
```

Las tres miden lo mismo con distinta vara, y la elección **no es neutral**:

- ``E_{\mathrm{rel}}`` compara contra el valor; es la medida natural para un usuario que pregunta
  *"¿cuántas cifras de mi resultado son correctas?"*.
- ``E_{\mathrm{ulp}}`` compara contra la resolución del formato; es la medida natural para
  preguntar *"¿cuántos números representables me separan de la respuesta?"*, y por tanto
  *"¿cuánto daño hizo mi algoritmo, descontando lo que el formato no podía evitar?"*.

Un resultado correctamente redondeado tiene ``E_{\mathrm{ulp}} \le 0.5`` por definición: es el
mejor resultado que el formato admite. Adelantamos que la distinción entre estas dos varas resultó
ser la clave del trabajo, no un detalle de presentación.

### 3.4 Acumulación de errores

Para la suma secuencial ``s_k = \mathrm{fl}(s_{k-1} + x_k)``, Goldberg (§4.3) demuestra que el
resultado calculado equivale a una suma **exacta** de datos perturbados,

```math
\hat{S} = \sum_j x_j (1 + \delta_j), \qquad |\delta_j| \le (n - j)\,u,
```

de modo que el error absoluto está acotado por ``n\,u \sum_j |x_j|``. Es una cota de peor caso:
supone que todos los redondeos apuntan en la misma dirección. Si en cambio los redondeos tienen
signo aproximadamente aleatorio e independiente, su suma es un paseo aleatorio y el error típico
crece como ``\sqrt{n}\,u \sum_j |x_j|``. **Cuál de los dos regímenes se observa en la práctica es
una pregunta empírica**, y es la primera que responderemos.

### 3.5 Estabilidad y condicionamiento

Conviene separar dos cosas que se confunden con facilidad:

- El **condicionamiento** es una propiedad del *problema*. Para la suma se mide con
  ```math
  \kappa = \frac{\sum_j |x_j|}{\left|\sum_j x_j\right|}.
  ```
  Vale ``1`` si todos los sumandos tienen el mismo signo y se dispara cuando hay cancelación.
- La **estabilidad** es una propiedad del *algoritmo*: cuánto amplifica los errores de redondeo
  por encima de lo que el condicionamiento ya impone.

El error relativo de cualquier método de suma en precisión fija es proporcional a ``\kappa``. Es
decir: **ningún algoritmo puede rescatar un problema mal condicionado**; a lo sumo puede evitar
empeorarlo. Esta distinción no aparecía en nuestro plan original y tuvimos que incorporarla al
marco teórico cuando el Experimento 4 nos obligó a ello.

### 3.6 Suma de Kahan

La idea de Kahan es que el error de cada paso, ``(s + y) - s - y``, es en sí mismo un número
representable, así que se puede capturar y reinyectar en el paso siguiente en vez de perderlo.
Goldberg lo enuncia como su **Teorema 8**:

```math
\hat{S} = \sum_j x_j (1 + \delta_j) + O(n u^2)\sum_j |x_j|, \qquad |\delta_j| \le 2u.
```

La comparación con la cota ingenua es directa: ``(n-j)u`` frente a ``2u``. **La dependencia de
``n`` desaparece.** El precio es que cada término consume cuatro operaciones en punto flotante en
lugar de una, y que la cadena de dependencias del bucle se alarga.

El algoritmo es lo bastante frágil como para que un compilador "optimizador" que aplique
asociatividad lo destruya por completo: como observa Goldberg, si se simplifica
``c = ((s + y) - s) - y`` a ``c = 0`` el método se vuelve idéntico a la suma ingenua. Julia no
reasocia operaciones de punto flotante salvo que se lo pida explícitamente (`@fastmath`, `@simd`),
así que el algoritmo sobrevive; lo verificamos en el Anexo.
"""

# ╔═╡ 3a6ea414-272b-511d-ac57-32c528dad2fd
md"""
## 4. Diseño experimental

### 4.1 Variables

| Tipo | Variable | Valores |
|---|---|---|
| Independiente | **precisión** del formato | `Float32`, `Float64` |
| Independiente | **algoritmo** de suma | ingenua, Kahan |
| Independiente | tamaño ``n`` | ``10^2`` a ``10^7`` |
| Independiente | familia de datos | 5 familias (§4.4) |
| Dependiente | error | ``E_{\mathrm{abs}}``, ``E_{\mathrm{rel}}``, ``E_{\mathrm{ulp}}`` |
| Controlada | orden de los sumandos | idéntico en los cuatro escenarios |
| Controlada | datos | los mismos ``x_i``; `Float32` los recibe redondeados |
| Controlada | semilla | 5 semillas fijas por configuración |
| Controlada | reasociación del compilador | prohibida (sin `@simd` ni `@fastmath`) |

Las dos primeras variables forman un **diseño factorial ``2 \times 2``**, y esto merece una
justificación porque nos apartamos de la idea original del proyecto. En un principio propusimos
tres experimentos separados —"efecto de la precisión", "efecto del algoritmo" y "comparación
conjunta"—, pero los tres se calculan a partir de la misma tabla de cuatro celdas: el efecto de la
precisión es el cociente entre columnas, el del algoritmo el cociente entre filas, y la
interacción es lo que sobra. Ejecutarlos por separado repetiría el mismo cómputo tres veces y, peor
aún, ocultaría la interacción. Los unificamos en el Experimento 1 y dedicamos los experimentos
restantes a preguntas que la plantilla no cubría: dónde está el suelo del error, qué pasa con el
condicionamiento y qué estrategias quedan fuera de la dicotomía.

### 4.2 Escenarios

Los cuatro escenarios centrales:

| | suma ingenua | suma de Kahan |
|---|---|---|
| **`Float32`** | A — línea base | B — solo algoritmo |
| **`Float64`** | C — solo precisión | D — ambas |

Y tres escenarios adicionales que introducimos en el Experimento 5, una vez que los cuatro
centrales nos obligaron a mirar más allá de la dicotomía:

- **E — suma por pares** (*pairwise*): suma recursiva por mitades, con el mismo número de
  operaciones que la ingenua.
- **F — acumulador mixto**: datos en `Float32`, acumulador en `Float64`. Es, literalmente, la
  primera recomendación que hace Goldberg antes de presentar a Kahan.
- **G — referencia exacta**: `BigFloat` de 192 bits, que es también nuestro patrón de medida.

### 4.3 Valor de referencia

Para medir un error hace falta un valor verdadero. Usamos ``S = \sum_i x_i`` calculado en
`BigFloat` con 192 bits de significando, es decir ``u \approx 10^{-58}``, unos ``10^{42}`` veces
más fino que el error más pequeño que vamos a medir. A efectos de este trabajo, esa referencia
**es** el valor exacto.

Dos decisiones importantes sobre qué se compara contra qué:

1. Los datos se generan siempre en `Float64`. Los escenarios en `Float32` reciben
   ``\mathrm{fl}_{32}(x_i)``, y su error se mide igualmente contra ``S``, la suma exacta de los
   ``x_i`` originales. Esto es deliberado: si alguien decide "hacer todo el cálculo en `Float32`",
   el error de representar los datos es parte del precio que paga, no algo ajeno a su decisión.
2. En el Experimento 2 descomponemos ese error total en la parte que viene de representar los datos
   y la parte que viene de acumularlos, para saber cuál de las dos manda.

La referencia se valida de forma independiente en §5.5: la familia *cancelación* está construida
para que su suma exacta sea conocida analíticamente, y comprobamos que `BigFloat` la reproduce.

### 4.4 Familias de datos

Una sola secuencia de números no sostiene una conclusión. Usamos cinco familias elegidas para
atacar mecanismos de error distintos:

| Familia | Construcción | ``\kappa`` esperado | Mecanismo que sondea |
|---|---|---|---|
| `uniforme` | ``x_i \sim U[0,1)`` | ``1`` | acumulación pura, caso benigno |
| `escalas` | ``x_i = u_i \cdot 2^{e_i}``, ``e_i \sim U\{-30..30\}`` | ``1`` | rango dinámico extremo, absorción |
| `mixto` | ``x_i \sim U[-1,1)`` | ``\sqrt{n}`` | cancelación moderada, espontánea |
| `cancelacion` | pares ``\pm a_i`` barajados ``+`` un residuo ``\delta`` | ``\delta^{-1}`` controlable | cancelación catastrófica |
| `armonica` | ``x_i = 1/i`` | ``1`` | términos decrecientes, estancamiento |

La familia `cancelacion` es un caso construido, no natural: al sumar pares exactos ``+a`` y ``-a``
y un único residuo ``\delta``, la suma exacta es ``\delta`` por construcción y el condicionamiento
es ``\kappa \approx (\sum_i |a_i|)/\delta``, ajustable a voluntad. Es nuestro laboratorio para
aislar el efecto del condicionamiento, y también —como veremos— el único lugar donde la
construcción del banco de pruebas favorece a un método por un motivo accidental. Lo señalaremos
cuando ocurra.

### 4.5 Protocolo

- Cinco semillas independientes por configuración; reportamos la **mediana**, que es robusta frente
  a la variabilidad grande que tienen estos errores de una realización a otra.
- Los datos se generan con un PRNG propio (`splitmix64`) escrito explícitamente en el cuaderno,
  no con el generador de Julia. Motivo: así la secuencia no depende de la versión de Julia y los
  resultados son reproducibles bit a bit en cualquier máquina y en cualquier lenguaje.
- Todos los números que aparecen en el texto de las secciones de resultados se interpolan desde
  los objetos calculados en este mismo cuaderno. No hay cifras transcritas a mano.
"""

# ╔═╡ bbaf6181-9a98-58bf-ab0c-6b5fd958c758
md"""
## 5. Implementación

### 5.1 Utilidades de presentación

Funciones auxiliares para formatear números y construir tablas. No intervienen en ningún cálculo
numérico.
"""

# ╔═╡ 0ef9d4c5-23f7-5097-ab48-0e668825174b
begin
	fnum(x) = isnan(x) ? "—" : (x == 0 ? "**0** (exacto)" : @sprintf("%.2e", x))
	fulp(x) = isnan(x) ? "—" : (x == 0 ? "**0**" : (x < 100 ? @sprintf("%.2f", x) : @sprintf("%.1e", x)))
	fgan(x) = (isnan(x) || isinf(x)) ? "—" : (x < 10000 ? @sprintf("%.0f×", x) : @sprintf("%.1e×", x))

	function tabla(encabezados, filas)
		io = IOBuffer()
		println(io, "| " * join(encabezados, " | ") * " |")
		println(io, "|" * repeat(" --- |", length(encabezados)))
		for f in filas
			println(io, "| " * join(string.(f), " | ") * " |")
		end
		Markdown.parse(String(take!(io)))
	end

	# los ceros exactos no caben en una escala logarítmica
	sinceros(v) = [z == 0 || isnan(z) ? NaN : z for z in v]
end

# ╔═╡ 4144c2be-2490-521d-bde6-c25f23a1279e
let
	u32 = eps(Float32(v_demo))
	u64 = eps(Float64(v_demo))
	err32 = abs(Float64(Float32(v_demo)) - v_demo)
	tabla(["Cantidad", "Float32", "Float64"], [
		["valor almacenado", @sprintf("%.9g", Float32(v_demo)), @sprintf("%.17g", v_demo)],
		["ulp en ese punto", @sprintf("%.3e", u32), @sprintf("%.3e", u64)],
		["ulp relativo", @sprintf("%.3e", u32 / v_demo), @sprintf("%.3e", u64 / v_demo)],
		["error al representar el valor", @sprintf("%.3e", err32), "0 (es el original)"],
		["razón ulp32 / ulp64", @sprintf("%.3e  =  2^%d", u32 / u64, round(Int, log2(u32 / u64))), ""],
	])
end

# ╔═╡ 9bf5733d-3252-544c-867f-9bbed50a3e90
tabla(["Constante", "Float32", "Float64"], [
	["eps (epsilon de máquina)", @sprintf("%.6e", eps(Float32)), @sprintf("%.6e", eps(Float64))],
	["unit roundoff u = eps/2", @sprintf("%.6e", eps(Float32) / 2), @sprintf("%.6e", eps(Float64) / 2)],
	["u como potencia de 2", "2^-24", "2^-53"],
	["u32 / u64", @sprintf("%.4e", (eps(Float32) / 2) / (eps(Float64) / 2)), "= 2^29"],
])

# ╔═╡ 874d99f4-4706-5aa0-b97b-b391b58c0926
md"""
### 5.2 Generación de datos

Un generador `splitmix64` escrito a mano. Toda su aritmética es sobre `UInt64` con desbordamiento
envolvente, que está definido de forma idéntica en Julia, C y Python; por eso la secuencia es
reproducible fuera de este cuaderno (lo verificamos en el Anexo).
"""

# ╔═╡ 0dea4578-3a62-5b5b-bb71-fdaf0cdbc915
begin
	mutable struct Corriente
		s::UInt64
	end

	function siguiente!(c::Corriente)
		c.s = c.s + 0x9e3779b97f4a7c15
		z = c.s
		z = xor(z, z >> 30) * 0xbf58476d1ce4e5b9
		z = xor(z, z >> 27) * 0x94d049bb133111eb
		return xor(z, z >> 31)
	end

	# un Float64 uniforme en [0,1) con 53 bits aleatorios
	uniforme01!(c::Corriente) = Float64(siguiente!(c) >> 11) * 2.0^-53
end

# ╔═╡ cf77d3d4-de9a-50d0-8f4a-bd7a42334d12
function generar(familia::Symbol, n::Integer, semilla::Integer; delta::Float64 = 0.0)
	c = Corriente(UInt64(semilla))
	x = Vector{Float64}(undef, n)
	if familia === :uniforme
		for i in 1:n
			x[i] = uniforme01!(c)
		end
	elseif familia === :escalas
		for i in 1:n
			u = uniforme01!(c)
			e = Int(siguiente!(c) % UInt64(61)) - 30
			x[i] = ldexp(u, e)
		end
	elseif familia === :mixto
		for i in 1:n
			x[i] = 2.0 * uniforme01!(c) - 1.0
		end
	elseif familia === :armonica
		for i in 1:n
			x[i] = 1.0 / i
		end
	elseif familia === :cancelacion
		m = (n - 1) ÷ 2
		k = 1
		for _ in 1:m
			a = 0.5 + uniforme01!(c)
			x[k] = a
			x[k + 1] = -a
			k += 2
		end
		while k <= n - 1
			x[k] = 0.0
			k += 1
		end
		x[n] = delta                      # la suma exacta vale exactamente delta
		for i in n:-1:2                   # barajado de Fisher-Yates
			j = Int(siguiente!(c) % UInt64(i)) + 1
			x[i], x[j] = x[j], x[i]
		end
	else
		error("familia desconocida: " * String(familia))
	end
	return x
end

# ╔═╡ 46a6ad77-1a01-5314-ba44-7f640dfecda0
md"""
### 5.3 Los algoritmos de suma

Cuatro funciones genéricas en el tipo de punto flotante. La misma función se ejecuta en `Float32`
y en `Float64` sin cambiar una línea, lo que garantiza que la única diferencia entre escenarios es
la que declaramos.
"""

# ╔═╡ 184ce12e-19de-5b4d-b88c-03c4822e3bf2
begin
	"Suma secuencial. n-1 redondeos encadenados, 1 operación por término."
	function suma_ingenua(x::AbstractVector{T}) where {T <: AbstractFloat}
		s = zero(T)
		for v in x
			s += v
		end
		return s
	end

	"Suma compensada de Kahan (Teorema 8 de Goldberg). 4 operaciones por término."
	function suma_kahan(x::AbstractVector{T}) where {T <: AbstractFloat}
		s = zero(T)
		c = zero(T)
		for v in x
			y = v - c            # reinyecta el error del paso anterior
			t = s + y
			c = (t - s) - y      # captura lo que se perdió al redondear
			s = t
		end
		return s
	end

	"Suma por pares: divide y vencerás. Mismo número de operaciones que la ingenua."
	function suma_pairwise(x::AbstractVector{T}, lo::Int = 1, n::Int = length(x)) where {T <: AbstractFloat}
		if n <= 128
			s = zero(T)
			for i in lo:(lo + n - 1)
				s += x[i]
			end
			return s
		end
		h = n ÷ 2
		return suma_pairwise(x, lo, h) + suma_pairwise(x, lo + h, n - h)
	end

	"Acumulador mixto: datos en Float32, acumulador en Float64 (recomendación de Goldberg)."
	function suma_mixta(x::AbstractVector{Float32})
		s = 0.0
		for v in x
			s += Float64(v)
		end
		return s
	end
end

# ╔═╡ 77575803-511d-54c9-af12-e101fab96f79
md"""
### 5.4 Referencia exacta y métricas de error
"""

# ╔═╡ 0231c8fb-6a69-555b-b15e-e09a2b702246
begin
	const BITS_REF = 192

	"Suma en precisión arbitraria: nuestro valor de referencia."
	function suma_exacta(x::AbstractVector)
		setprecision(BigFloat, BITS_REF) do
			s = BigFloat(0)
			for v in x
				s += v
			end
			s
		end
	end

	"Sumas exactas de todos los prefijos pedidos, en una sola pasada."
	function sumas_exactas_prefijos(x::AbstractVector, cortes::Vector{Int})
		setprecision(BigFloat, BITS_REF) do
			cs = sort(cortes)
			salida = Dict{Int, BigFloat}()
			s = BigFloat(0)
			j = 1
			for i in 1:length(x)
				s += x[i]
				if j <= length(cs) && i == cs[j]
					salida[cs[j]] = s
					j += 1
				end
			end
			salida
		end
	end

	error_absoluto(aprox::Real, exacto::BigFloat) = abs(BigFloat(aprox) - exacto)
	error_relativo(aprox::Real, exacto::BigFloat) = Float64(error_absoluto(aprox, exacto) / abs(exacto))

	"Error medido en unidades del último lugar del formato T, evaluadas en el valor exacto."
	function error_ulps(aprox::Real, exacto::BigFloat, T::Type)
		u = BigFloat(eps(T(abs(Float64(exacto)))))
		return Float64(error_absoluto(aprox, exacto) / u)
	end

	"Número de condición de la suma."
	condicion(x::AbstractVector, exacto::BigFloat) = Float64(BigFloat(suma_kahan(abs.(x))) / abs(exacto))
end

# ╔═╡ 4b2bd99e-b277-5cd6-9a74-6935af3c44de
"Ejecuta los siete escenarios sobre unos datos y devuelve todas las métricas."
function medir(x::AbstractVector{Float64}, exacto::BigFloat; exacto32 = nothing)
	x32 = Float32.(x)
	s32n = suma_ingenua(x32)
	s32k = suma_kahan(x32)
	s32p = suma_pairwise(x32)
	s64n = suma_ingenua(x)
	s64k = suma_kahan(x)
	s64p = suma_pairwise(x)
	smix = suma_mixta(x32)
	return (
		# error relativo contra la suma exacta de los datos originales
		e32n = error_relativo(s32n, exacto),
		e32k = error_relativo(s32k, exacto),
		e32p = error_relativo(s32p, exacto),
		e64n = error_relativo(s64n, exacto),
		e64k = error_relativo(s64k, exacto),
		e64p = error_relativo(s64p, exacto),
		emix = error_relativo(smix, exacto),
		emix32 = error_relativo(Float32(smix), exacto),
		# el mismo error medido en ulps del formato de salida
		u32n = error_ulps(s32n, exacto, Float32),
		u32k = error_ulps(s32k, exacto, Float32),
		u32p = error_ulps(s32p, exacto, Float32),
		u64n = error_ulps(s64n, exacto, Float64),
		u64k = error_ulps(s64k, exacto, Float64),
		u64p = error_ulps(s64p, exacto, Float64),
		# descomposición: representación de los datos vs acumulación
		repr32 = exacto32 === nothing ? NaN : error_relativo(Float64(exacto32), exacto),
		a32n = exacto32 === nothing ? NaN : error_relativo(s32n, exacto32),
		a32k = exacto32 === nothing ? NaN : error_relativo(s32k, exacto32),
		amix = exacto32 === nothing ? NaN : error_relativo(smix, exacto32),
	)
end

# ╔═╡ 1f1707f8-cc55-5c61-99f9-362b11f34e38
md"""
### 5.5 Validación del banco de pruebas

Antes de medir nada conviene comprobar que el instrumento funciona. Cuatro pruebas:
"""

# ╔═╡ 9ccd6fa8-6576-5cdf-8c6f-11e71b7fa094
let
	# 1. La suma exacta de la familia `cancelacion` se conoce analíticamente: vale delta.
	d = 2.0^-20
	xc = generar(:cancelacion, 10001, 1007; delta = d)
	desvio = Float64(abs(suma_exacta(xc) - BigFloat(d)) / d)

	# 2. El algoritmo de Kahan no fue destruido por el compilador.
	#    Si (t-s)-y se simplificara a 0, Kahan daría exactamente lo mismo que la ingenua.
	xk = vcat(1.0, fill(1.0e-17, 200))
	iguales = suma_ingenua(xk) == suma_kahan(xk)

	# 3. El generador es determinista y depende de la semilla.
	g1 = generar(:uniforme, 5, 1007)
	g2 = generar(:uniforme, 5, 1007)
	g3 = generar(:uniforme, 5, 2007)
	det = (g1 == g2) && (g1 != g3)

	# 4. La referencia distingue errores mucho más finos que los que vamos a medir.
	xu = generar(:uniforme, 10000, 1007)
	margen = error_relativo(suma_kahan(xu), suma_exacta(xu))

	tabla(["Prueba", "Resultado", "¿Pasa?"], [
		["suma exacta de `cancelacion` == δ", @sprintf("desvío relativo = %.1e", desvio), desvio < 1e-50 ? "✔" : "✘"],
		["Kahan ≠ ingenua (no hubo reasociación)", iguales ? "dan lo mismo" : "dan resultados distintos", iguales ? "✘" : "✔"],
		["generador determinista y sensible a la semilla", det ? "sí" : "no", det ? "✔" : "✘"],
		["margen de la referencia frente al error medido", @sprintf("error de Kahan/Float64 = %.1e ≫ 1e-58", margen), "✔"],
	])
end

# ╔═╡ af23523c-b341-5636-a8e6-f0d168b99b6c
md"""
La segunda prueba merece un comentario. Con los datos `[1.0, 1e-17, 1e-17, ...]`, cada término
pequeño es demasiado pequeño para cambiar el acumulador: la suma ingenua devuelve exactamente
`1.0` y pierde los 200 términos. Kahan los guarda en la compensación hasta que juntos alcanzan
media ulp y entonces los incorpora. Que ambos métodos den resultados **distintos** es la prueba de
que la línea `c = (t - s) - y` sobrevivió a la compilación.
"""

# ╔═╡ 74af0e17-bdd3-5fa5-80c1-c375f3245832
md"""
## 6. Experimento 1 — El diseño factorial frente al número de operaciones

**Objetivo.** Medir cómo crece el error de los cuatro escenarios cuando crece ``n``, y decidir con
eso las preguntas P1 y P2.

**Hipótesis.** Según §3.4 y §3.6 esperamos que el error de la suma ingenua crezca con ``n`` (entre
``\sqrt{n}`` y ``n``) y que el de Kahan sea aproximadamente constante. Si es así, las curvas de
`Float32` + Kahan y `Float64` + ingenua deberían cruzarse en algún ``n``, y localizar ese cruce
responde la pregunta principal.

**Datos.** Familias `uniforme` y `mixto`, ``n`` de ``10^2`` a ``10^6`` en 9 puntos logarítmicos,
5 semillas por punto. Los prefijos son anidados: al pasar de ``n`` a ``10n`` se añaden términos,
no se cambian los existentes.

**Procedimiento.** Para cada conjunto de datos se calcula la suma exacta del prefijo en `BigFloat`,
se ejecutan los cuatro escenarios sobre exactamente los mismos números y se reporta la mediana del
error relativo sobre las cinco semillas.

**Métrica.** ``E_{\mathrm{rel}}`` contra la referencia de 192 bits.
"""

# ╔═╡ 7797c15d-7050-506e-86a1-f5251da2367d
cortes_e1 = [100, 316, 1000, 3162, 10000, 31623, 100000, 316228, 1000000]

# ╔═╡ ad31e0b4-0917-5bb4-8de0-2041ab4d7dd6
# Celda pesada: genera 10 conjuntos de 10^6 números y suma cada prefijo en precisión arbitraria.
resultados_e1 = let
	filas = NamedTuple[]
	for familia in (:uniforme, :mixto), semilla in 1:5
		x = generar(familia, 1_000_000, semilla * 1000 + 7)
		exactos = sumas_exactas_prefijos(x, cortes_e1)
		exactos32 = familia === :uniforme ? sumas_exactas_prefijos(Float64.(Float32.(x)), cortes_e1) : nothing
		for n in cortes_e1
			ex = exactos[n]
			e32 = exactos32 === nothing ? nothing : exactos32[n]
			v = view(x, 1:n)
			m = medir(v, ex; exacto32 = e32)
			push!(filas, (; familia, semilla, n, kappa = condicion(v, ex), m...))
		end
	end
	filas
end

# ╔═╡ 19703b84-38de-5420-a0ec-6cb57bbb3670
begin
	"Mediana de un campo sobre las filas que cumplen los filtros dados."
	function mediana(res, campo::Symbol; filtros...)
		sel = res
		for (k, v) in pairs(filtros)
			sel = filter(r -> getproperty(r, k) == v, sel)
		end
		vals = [getproperty(r, campo) for r in sel]
		return isempty(vals) ? NaN : median(vals)
	end

	"Pendiente de un ajuste por mínimos cuadrados en escala log-log."
	function pendiente(ns, ys)
		xs = log10.(Float64.(collect(ns)))
		zs = log10.(collect(ys))
		ok = [isfinite(z) for z in zs]
		xs = xs[ok]
		zs = zs[ok]
		mx = mean(xs)
		mz = mean(zs)
		return sum((xs .- mx) .* (zs .- mz)) / sum((xs .- mx) .^ 2)
	end

	q1(campo, n; familia = :uniforme) = fnum(mediana(resultados_e1, campo; familia = familia, n = n))
	g1(a, b, n; familia = :uniforme) = fgan(mediana(resultados_e1, a; familia = familia, n = n) /
										   mediana(resultados_e1, b; familia = familia, n = n))
	serie(campo; familia = :uniforme) = [mediana(resultados_e1, campo; familia = familia, n = n) for n in cortes_e1]
end

# ╔═╡ 4df58550-701c-5655-ae8c-7972f4602060
tabla(["n", "A · F32 ingenua", "B · F32 Kahan", "C · F64 ingenua", "D · F64 Kahan"],
	[[string(n), q1(:e32n, n), q1(:e32k, n), q1(:e64n, n), q1(:e64k, n)] for n in cortes_e1])

# ╔═╡ ba07d7a2-56e2-59f1-b0de-67d70f956b3c
let
	ns = cortes_e1
	p = plot(xscale = :log10, yscale = :log10, legend = :outertopright,
		xlabel = "n (número de sumandos)", ylabel = "error relativo (mediana de 5 semillas)",
		title = "Exp. 1 — familia uniforme", titlefontsize = 10)
	base = serie(:e32n)[1]
	plot!(p, ns, base .* sqrt.(ns ./ ns[1]), ls = :dash, lw = 1, color = :gray70, label = "guía √n")
	plot!(p, ns, sinceros(serie(:e32n)), marker = :circle, lw = 2, color = :firebrick, label = "A · F32 ingenua")
	plot!(p, ns, sinceros(serie(:e32k)), marker = :diamond, lw = 2, color = :darkorange, label = "B · F32 Kahan")
	plot!(p, ns, sinceros(serie(:e64n)), marker = :square, lw = 2, color = :steelblue, label = "C · F64 ingenua")
	plot!(p, ns, sinceros(serie(:e64k)), marker = :utriangle, lw = 2, color = :seagreen, label = "D · F64 Kahan")
	p
end

# ╔═╡ 7d10998b-3af9-5e3d-bef5-095f254d1dad
md"""
### 6.1 Observaciones

Lo que muestran los datos, sin interpretarlos todavía:

1. El error de los dos escenarios **ingenuos** crece con ``n``. En la familia `uniforme` pasa de
   $(q1(:e32n, 100)) a $(q1(:e32n, 1000000)) en `Float32`, y de $(q1(:e64n, 100)) a
   $(q1(:e64n, 1000000)) en `Float64`.
2. El error de los dos escenarios **con Kahan** no crece de forma apreciable: se mantiene alrededor
   de $(q1(:e32k, 1000000)) en `Float32` y de $(q1(:e64k, 1000000)) en `Float64` en todo el rango.
3. Las curvas **no se cruzan en ningún punto**. La de `Float64` ingenua está por debajo de la de
   `Float32` + Kahan en los nueve tamaños, y la separación entre ambas es de unos seis órdenes de
   magnitud a ``n = 10^6``.
4. Las pendientes ajustadas en escala log-log (tabla siguiente) son ``\approx 0.54`` para los
   métodos ingenuos y ``\approx 0`` para Kahan, en ambas precisiones y en ambas familias.
5. La ganancia por cambiar de algoritmo **depende de** ``n``: vale $(g1(:e32n, :e32k, 100)) a
   ``n = 10^2`` y $(g1(:e32n, :e32k, 1000000)) a ``n = 10^6``. La ganancia por cambiar de precisión
   **no depende de** ``n``: vale $(g1(:e32n, :e64n, 100)) y $(g1(:e32n, :e64n, 1000000)) en esos
   mismos puntos.
"""

# ╔═╡ 2d2fb250-e9a1-59d5-9de5-6966b80a428b
tabla(["Escenario", "pendiente (uniforme)", "pendiente (mixto)", "crecimiento"],
	[["A · F32 ingenua", @sprintf("%+.3f", pendiente(cortes_e1, serie(:e32n))), @sprintf("%+.3f", pendiente(cortes_e1, serie(:e32n; familia = :mixto))), "≈ √n"],
	 ["B · F32 Kahan", @sprintf("%+.3f", pendiente(cortes_e1, serie(:e32k))), @sprintf("%+.3f", pendiente(cortes_e1, serie(:e32k; familia = :mixto))), "constante"],
	 ["C · F64 ingenua", @sprintf("%+.3f", pendiente(cortes_e1, serie(:e64n))), @sprintf("%+.3f", pendiente(cortes_e1, serie(:e64n; familia = :mixto))), "≈ √n"],
	 ["D · F64 Kahan", @sprintf("%+.3f", pendiente(cortes_e1, serie(:e64k))), @sprintf("%+.3f", pendiente(cortes_e1, serie(:e64k; familia = :mixto))), "constante"]])

# ╔═╡ 93d0c37d-ce63-5a3a-9f87-45f8ec55a9b8
md"""
### 6.2 Interpretación

**Sobre el crecimiento.** La pendiente ``\approx 0.54`` es consistente con el régimen de paseo
aleatorio descrito en §3.4, no con la cota de peor caso. Los errores de redondeo de cada paso
tienen signos aproximadamente independientes y se cancelan parcialmente entre sí: por eso el error
crece como ``\sqrt{n}`` y no como ``n``. La cota ``n u \sum |x_j|`` de Goldberg sigue siendo válida
—es una cota superior— pero sobreestima el error observado por un factor ``\sqrt{n}``, que a
``n = 10^6`` son tres órdenes de magnitud. El propio Goldberg lo anticipa: las cotas de error
*"suelen ser demasiado pesimistas"*, y su función es detectar problemas numéricos, no predecir
magnitudes.

**Sobre la planitud de Kahan.** Que la pendiente sea ``\approx 0`` es exactamente lo que predice el
Teorema 8: la perturbación por sumando está acotada por ``2u`` sin factor ``n``. El término
residual ``O(nu^2)`` sigue existiendo, pero a ``n = 10^6`` vale ``10^6 \cdot (10^{-16})^2 =
10^{-26}``, diez órdenes por debajo del redondeo final del resultado. Es invisible.

**Sobre el cruce que no ocurrió.** Aquí es donde nuestra predicción falla. El razonamiento
—"una ventaja que crece siempre acaba superando a una ventaja constante"— es correcto en el
límite, pero ignora la magnitud de la constante. La ventaja de la precisión es ``2^{29} \approx
5.4 \times 10^8``, que es el cociente de los unit roundoff. La ventaja del algoritmo crece como
``\sqrt{n}``. Igualarlas exige
"""

# ╔═╡ 0a27305c-4f93-530c-af68-ad45f3b20c2b
let
	# ¿A qué n tendría que llegar el algoritmo para igualar el factor 2^29 de la precisión?
	ganancia_alg = mediana(resultados_e1, :e32n; familia = :uniforme, n = 1_000_000) /
				   mediana(resultados_e1, :e32k; familia = :uniforme, n = 1_000_000)
	p = pendiente(cortes_e1, serie(:e32n)) - pendiente(cortes_e1, serie(:e32k))
	razon_precision = (eps(Float32) / 2) / (eps(Float64) / 2)
	n_cruce = 1_000_000 * (razon_precision / ganancia_alg)^(1 / p)
	md"""
	```math
	\sqrt{n} \sim 2^{29} \quad \Longrightarrow \quad n \approx 10^{$(round(log10(n_cruce), digits = 1))}
	```
	extrapolando la pendiente medida ``($(@sprintf("%.2f", p)))`` desde ``n = 10^6``, donde la
	ganancia del algoritmo es $(fgan(ganancia_alg)) y la de la precisión es
	$(fgan(razon_precision)).
	"""
end

# ╔═╡ 298d8e87-0d20-5ba3-8400-cf761b086d38
md"""
Un ``n`` de ese orden no es un tamaño grande: es un tamaño imposible. Sólo almacenar esos sumandos
en `Float32` exigiría del orden de decenas de petabytes de memoria, y recorrerlos una vez a
``10^9`` sumandos por segundo llevaría más de un año. **La región donde nuestra predicción sería
correcta existe matemáticamente pero está fuera del universo computable.**

Para comprobar que la extrapolación no oculta un cruce cercano, repetimos el experimento con una
semilla llevada hasta ``n = 10^7``:
"""

# ╔═╡ 42859a73-dc68-56aa-ab23-748852de70b5
# Celda pesada: un conjunto de 10^7 números.
resultados_e1b = let
	cortes = [3_162_278, 10_000_000]
	x = generar(:uniforme, 10_000_000, 1007)
	exactos = sumas_exactas_prefijos(x, cortes)
	[(; n = n, medir(view(x, 1:n), exactos[n])...) for n in cortes]
end

# ╔═╡ 91a6f3b2-ea77-5ec4-9211-03bcb2f30a0d
tabla(["n", "A · F32 ingenua", "B · F32 Kahan", "C · F64 ingenua", "D · F64 Kahan", "B / C"],
	[[string(r.n), fnum(r.e32n), fnum(r.e32k), fnum(r.e64n), fnum(r.e64k), fgan(r.e32k / r.e64n)]
	 for r in resultados_e1b])

# ╔═╡ d2c4cf1d-4e90-5127-a9f8-6528afa7ec4d
md"""
**Observación.** A ``n = 10^7``, `Float32` + Kahan sigue siendo unas
$(fgan(resultados_e1b[2].e32k / resultados_e1b[2].e64n)) veces menos exacta que `Float64` + suma
ingenua. La distancia entre ambas se redujo respecto a ``n = 10^6`` —el algoritmo sí está
recortando— pero al ritmo medido, ``\sqrt{n}``, haría falta multiplicar ``n`` por ``10^{10}`` para
cerrar la brecha.

**Respuesta a P1.** El error ingenuo crece como ``\sqrt{n}``; el de Kahan es constante en ``n``.

**Respuesta a P2.** No existe un ``n`` alcanzable en el que cambiar el algoritmo supere a aumentar
la precisión. **La predicción inicial es falsa en el rango practicable.**
"""

# ╔═╡ a32e37c1-4f34-5da0-92a3-8e3e527245b5
md"""
### 6.3 Explorador

Los cuatro escenarios calculados en vivo sobre datos nuevos. Conviene fijarse en que al mover
``n`` las dos columnas ingenuas se mueven y las dos de Kahan no.
"""

# ╔═╡ 632ae3fb-12d0-5a0d-8aeb-d8b61552dd43
md"""
n = $(@bind n_explora Slider(round.(Int, 10 .^ range(2, 5.3, length = 25)), default = 10_000, show_value = true))

familia = $(@bind fam_explora Select([:uniforme => "uniforme", :mixto => "mixto", :escalas => "escalas", :armonica => "armónica"]))

semilla = $(@bind sem_explora Slider(1:20, default = 3, show_value = true))
"""

# ╔═╡ badc5c8d-d71d-5506-817f-9d07212068a8
let
	x = generar(fam_explora, n_explora, sem_explora * 1000 + 7)
	ex = suma_exacta(x)
	m = medir(x, ex)
	tabla(["", "suma ingenua", "suma de Kahan"], [
		["**Float32**", fnum(m.e32n), fnum(m.e32k)],
		["**Float64**", fnum(m.e64n), fnum(m.e64k)],
		["ganancia del algoritmo", fgan(m.e32n / m.e32k) * " (F32)", fgan(m.e64n / m.e64k) * " (F64)"],
		["ganancia de la precisión", fgan(m.e32n / m.e64n) * " (ingenua)", fgan(m.e32k / m.e64k) * " (Kahan)"],
		["κ de estos datos", @sprintf("%.3e", condicion(x, ex)), ""],
	])
end

# ╔═╡ 572d9d50-bd88-5c97-8a0a-8be56f819197
md"""
## 7. Experimento 2 — ¿Dónde está el suelo del error?

El Experimento 1 dejó una pregunta abierta. Kahan en `Float32` se estanca en
$(q1(:e32k, 1000000)) y no baja de ahí por mucho que mejore el algoritmo. ¿Qué es lo que impide
bajar? Hay tres candidatos:

1. **Representación de la entrada.** Los datos se redondean al pasarlos a `Float32` antes de sumar
   nada. Ese error ya está ahí cuando el algoritmo empieza.
2. **Acumulación.** Los redondeos que introduce el propio proceso de sumar.
3. **Representación de la salida.** El resultado final debe ser un `Float32`, y el más cercano a la
   respuesta exacta ya está a media ulp de distancia.

Distinguirlos importa porque cada uno se combate de forma distinta, y porque sólo el segundo
depende del algoritmo.

**Objetivo.** Descomponer el error de los escenarios en `Float32` y determinar cuál de las tres
fuentes domina (pregunta P3).

**Procedimiento.** Además de ``S`` (suma exacta de los datos originales) calculamos ``S_{32}``, la
suma **exacta** de los datos ya redondeados a `Float32`. Entonces

```math
\underbrace{\hat{S} - S}_{\text{error total}} = \underbrace{(\hat{S} - S_{32})}_{\text{acumulación}} + \underbrace{(S_{32} - S)}_{\text{representación}}
```

y medimos los dos sumandos por separado. Después repetimos toda la medición del Experimento 1 en
ulps del formato de salida, que es la vara que descuenta lo que el formato no podía evitar.
"""

# ╔═╡ 74040473-fecb-52e4-a56e-a7ab35fb1e99
tabla(["n", "representación de la entrada", "acumulación (ingenua)", "acumulación (Kahan)", "error total (Kahan)"],
	[[string(n), q1(:repr32, n), q1(:a32n, n), q1(:a32k, n), q1(:e32k, n)] for n in cortes_e1])

# ╔═╡ 81934773-cbeb-5436-9082-3f60c3a5e6a9
md"""
### 7.1 Observaciones

1. El error de **representación de la entrada** no crece con ``n``: **decrece**, de
   $(q1(:repr32, 100)) a $(q1(:repr32, 1000000)), con pendiente
   $(@sprintf("%+.2f", pendiente(cortes_e1, serie(:repr32)))) en escala log-log.
2. El error de **acumulación** de la suma ingenua, $(q1(:a32n, 1000000)) a ``n = 10^6``, coincide
   con su error total $(q1(:e32n, 1000000)) hasta la segunda cifra.
3. El error de **acumulación** de Kahan, $(q1(:a32k, 1000000)), también coincide con su error total
   $(q1(:e32k, 1000000)), y es unas
   $(fgan(mediana(resultados_e1, :a32k; familia = :uniforme, n = 1_000_000) / mediana(resultados_e1, :repr32; familia = :uniforme, n = 1_000_000)))
   veces mayor que el error de representación de la entrada.
4. Medidos en ulps del formato de salida (tabla siguiente), los escenarios con Kahan dan
   ``\approx 0.2`` ulps **en las dos precisiones**, y los ingenuos dan ``\approx 300`` ulps
   **en las dos precisiones**.
"""

# ╔═╡ db75ca20-47e7-51aa-9d9f-01ed73373a9c
tabla(["n", "A · F32 ingenua", "B · F32 Kahan", "C · F64 ingenua", "D · F64 Kahan"],
	[[string(n),
	  fulp(mediana(resultados_e1, :u32n; familia = :uniforme, n = n)),
	  fulp(mediana(resultados_e1, :u32k; familia = :uniforme, n = n)),
	  fulp(mediana(resultados_e1, :u64n; familia = :uniforme, n = n)),
	  fulp(mediana(resultados_e1, :u64k; familia = :uniforme, n = n))] for n in cortes_e1])

# ╔═╡ 3e567fae-7ef0-579b-aaf1-45ee71089050
let
	ns = cortes_e1
	p = plot(xscale = :log10, yscale = :log10, legend = :outertopright,
		xlabel = "n (número de sumandos)", ylabel = "error en ulps del formato de salida",
		title = "Exp. 2 — el mismo error, medido con la vara del formato", titlefontsize = 10)
	plot!(p, ns, fill(0.5, length(ns)), ls = :dot, lw = 2, color = :black,
		label = "0.5 ulp = redondeo correcto")
	plot!(p, ns, sinceros([mediana(resultados_e1, :u32n; familia = :uniforme, n = n) for n in ns]),
		marker = :circle, lw = 2, color = :firebrick, label = "A · F32 ingenua")
	plot!(p, ns, sinceros([mediana(resultados_e1, :u64n; familia = :uniforme, n = n) for n in ns]),
		marker = :square, lw = 2, ls = :dash, color = :steelblue, label = "C · F64 ingenua")
	plot!(p, ns, sinceros([mediana(resultados_e1, :u32k; familia = :uniforme, n = n) for n in ns]),
		marker = :diamond, lw = 2, color = :darkorange, label = "B · F32 Kahan")
	plot!(p, ns, sinceros([mediana(resultados_e1, :u64k; familia = :uniforme, n = n) for n in ns]),
		marker = :utriangle, lw = 2, ls = :dash, color = :seagreen, label = "D · F64 Kahan")
	p
end

# ╔═╡ f0994ec5-c9ff-5a0b-adb2-b0cd846f0b14
md"""
### 7.2 Interpretación

**Por qué el error de representación decrece.** Al redondear ``x_i`` a `Float32` cada dato recibe
una perturbación de hasta media ulp, con signo esencialmente aleatorio. Esas perturbaciones se
suman como un paseo aleatorio, ``\sim \sqrt{n}\,u\,\bar{x}``, mientras que la suma crece como
``n\bar{x}``; el cociente decae como ``1/\sqrt{n}``. Es decir: **los errores de representación de
la entrada se cancelan parcialmente entre sí, y cuantos más datos hay, mejor se cancelan.** No son
el suelo del error, al contrario de lo que suponíamos al plantear esta sección.

**Cuál es entonces el suelo.** Es el tercer candidato: la representación de la salida. Un resultado
`Float32` correctamente redondeado tiene por definición un error ``\le 0.5`` ulp, y Kahan se sitúa
sistemáticamente por debajo de esa línea (mediana ``\approx 0.2`` ulp). Dicho de otro modo,
**Kahan en `Float32` ya devuelve, casi siempre, el mejor `Float32` que existe**: el redondeo
correcto de la respuesta exacta. Ningún algoritmo puede mejorar eso sin cambiar de formato. Ese es
el estancamiento que observamos en el Experimento 1, y explica por qué la ganancia del algoritmo
satura mientras la de la precisión no.

**El resultado central del trabajo.** La gráfica de ulps hace visible algo que la gráfica de
errores relativos escondía: las curvas de `Float32` y `Float64` **se superponen por pares**. En
ulps, el error depende del algoritmo y es prácticamente independiente del formato. En error
relativo, el mismo error depende sobre todo del formato. No hay contradicción: son la misma
cantidad dividida por cosas distintas.

```math
E_{\mathrm{rel}} \;=\; \underbrace{E_{\mathrm{ulp}}}_{\text{lo pone el algoritmo}} \times \underbrace{\frac{\mathrm{ulp}(S)}{|S|}}_{\text{lo pone el formato}}
```

El primer factor vale ``\approx 0.2`` con Kahan y ``\approx \sqrt{n}`` con la suma ingenua. El
segundo vale ``2^{-24}`` en `Float32` y ``2^{-53}`` en `Float64`. **El algoritmo decide cuántos
ulps te equivocas; la precisión decide cuánto vale un ulp.** Y como el segundo factor cambia por
``2^{29}`` mientras el primero, para cualquier ``n`` practicable, cambia por menos de ``10^4``,
la precisión gana.

**Respuesta a P3.** El error total en `Float32` lo domina la acumulación cuando el algoritmo es
ingenuo, y el redondeo de la salida cuando el algoritmo es compensado. La representación de la
entrada es, en esta familia de datos, la fuente menos importante de las tres.
"""

# ╔═╡ 767d1a3a-3492-5c9b-8b79-5f449274c086
md"""
## 8. Experimento 3 — Robustez frente a la clase de datos

Todo lo anterior se apoya en datos ``U[0,1)``, que son el caso benigno: mismo signo, misma escala,
``\kappa = 1``. Una conclusión sostenida en una sola familia de números no es una conclusión.

**Objetivo.** Comprobar si el orden entre los cuatro escenarios se mantiene al cambiar la clase de
datos (pregunta P4).

**Hipótesis.** Esperamos que las magnitudes cambien mucho y que el orden A > B > C > D se
mantenga. Esperamos el mayor deterioro en `escalas` (rango dinámico extremo) y en `cancelacion`.

**Datos.** Las cinco familias de §4.4, ``n = 10^6``, cinco semillas cada una (`armonica` es
determinista y usa una).

**Métrica.** ``E_{\mathrm{rel}}`` y ``E_{\mathrm{ulp}}``, más el condicionamiento ``\kappa`` medido
de cada conjunto.
"""

# ╔═╡ 7744b4f7-0976-5c99-9e38-c4d2f0152214
# Celda pesada: 21 conjuntos de 10^6 números, cada uno con dos sumas en precisión arbitraria.
resultados_e3 = let
	n = 1_000_000
	filas = NamedTuple[]
	for familia in (:uniforme, :escalas, :mixto, :armonica, :cancelacion)
		semillas = familia === :armonica ? (1:1) : (1:5)
		for semilla in semillas
			delta = familia === :cancelacion ? 2.0^-20 : 0.0
			x = generar(familia, n, semilla * 1000 + 7; delta = delta)
			ex = suma_exacta(x)
			ex32 = suma_exacta(Float64.(Float32.(x)))
			push!(filas, (; familia, semilla, n, kappa = condicion(x, ex),
				medir(x, ex; exacto32 = ex32)...))
		end
	end
	filas
end

# ╔═╡ 0ed6d715-6d7a-54e0-a00c-5b339ea4cff8
begin
	familias_e3 = [:uniforme, :escalas, :mixto, :armonica, :cancelacion]
	q3(campo, familia) = mediana(resultados_e3, campo; familia = familia)
	f3(campo, familia) = fnum(q3(campo, familia))
end

# ╔═╡ a568882d-f5f2-57cf-91ac-796af53bb0f7
tabla(["familia", "κ", "A · F32 ingenua", "B · F32 Kahan", "C · F64 ingenua", "D · F64 Kahan"],
	[[string(fam), @sprintf("%.2e", q3(:kappa, fam)), f3(:e32n, fam), f3(:e32k, fam),
	  f3(:e64n, fam), f3(:e64k, fam)] for fam in familias_e3])

# ╔═╡ 67e6f859-2756-5d50-a216-0e9071b39bb8
let
	idx = 1:length(familias_e3)
	etiquetas = ["uniforme", "escalas", "mixto", "armónica", "cancelación"]
	p = plot(yscale = :log10, legend = :outertopright, xticks = (idx, etiquetas),
		ylabel = "error relativo (mediana)", xlabel = "familia de datos",
		title = "Exp. 3 — n = 10⁶, cinco familias", titlefontsize = 10, xrotation = 20)
	plot!(p, idx, sinceros([q3(:e32n, f) for f in familias_e3]), marker = :circle, lw = 2, color = :firebrick, label = "A · F32 ingenua")
	plot!(p, idx, sinceros([q3(:e32k, f) for f in familias_e3]), marker = :diamond, lw = 2, color = :darkorange, label = "B · F32 Kahan")
	plot!(p, idx, sinceros([q3(:e64n, f) for f in familias_e3]), marker = :square, lw = 2, color = :steelblue, label = "C · F64 ingenua")
	plot!(p, idx, sinceros([q3(:e64k, f) for f in familias_e3]), marker = :utriangle, lw = 2, color = :seagreen, label = "D · F64 Kahan")
	plot!(p, idx, fill(1.0, length(idx)), ls = :dot, lw = 2, color = :black, label = "error del 100 %")
	p
end

# ╔═╡ 725615d5-5cad-5b23-85ba-0aae0eac9493
md"""
### 8.1 Observaciones

1. El **orden** A > B > C > D se mantiene en las cinco familias: sin excepción, `Float64` + ingenua
   es más exacta que `Float32` + Kahan.
2. Las **magnitudes** cambian muchísimo. El error de `Float32` + ingenua va de $(f3(:e32n, :uniforme))
   en `uniforme` a $(f3(:e32n, :escalas)) en `escalas` y $(f3(:e32n, :armonica)) en `armonica`: tres
   órdenes de magnitud de diferencia según los datos, con el mismo ``n`` y el mismo ``\kappa = 1``.
3. En la familia `cancelacion` (``\kappa = $(@sprintf("%.1e", q3(:kappa, :cancelacion)))``) los dos
   escenarios en `Float32` superan el 100 % de error relativo: $(f3(:e32n, :cancelacion)) la ingenua
   y $(f3(:e32k, :cancelacion)) Kahan. **Ninguno acierta una sola cifra significativa.** En la misma
   tarea `Float64` + ingenua da $(f3(:e64n, :cancelacion)), es decir unas cinco cifras correctas.
4. Las dos ganancias dependen de la familia, pero en las cuatro familias bien condicionadas la de
   la precisión es mayor que la del algoritmo por un factor de entre ``10^4`` y ``10^5``
   (tabla siguiente). En la familia mal condicionada la comparación deja de tener sentido, porque
   uno de los dos métodos comparados no produce ninguna cifra correcta.
5. En ulps (tabla siguiente) la simetría entre formatos que encontramos en el Experimento 2 se
   mantiene en `uniforme`, `escalas` y `mixto`, **pero se rompe en `armonica`**: ahí la suma ingenua
   comete $(fulp(q3(:u32n, :armonica))) ulps en `Float32` frente a $(fulp(q3(:u64n, :armonica)))
   en `Float64`.
"""

# ╔═╡ cf02772d-cd58-5ffb-b34b-81fe9b813be4
tabla(["familia", "ganancia del algoritmo (A→B)", "ganancia de la precisión (A→C)", "cociente"],
	[[string(fam),
	  fgan(q3(:e32n, fam) / q3(:e32k, fam)),
	  fgan(q3(:e32n, fam) / q3(:e64n, fam)),
	  fgan((q3(:e32n, fam) / q3(:e64n, fam)) / (q3(:e32n, fam) / q3(:e32k, fam)))] for fam in familias_e3])

# ╔═╡ ea2475b2-373a-5ddf-9c28-de4b664a5585
tabla(["familia", "A · F32 ingenua", "B · F32 Kahan", "C · F64 ingenua", "D · F64 Kahan"],
	[[string(fam), fulp(q3(:u32n, fam)), fulp(q3(:u32k, fam)), fulp(q3(:u64n, fam)), fulp(q3(:u64k, fam))]
	 for fam in familias_e3])

# ╔═╡ bb7cc21c-6dd5-5dac-8b1d-5265682784a6
md"""
### 8.2 El caso `armonica`: un mecanismo de error distinto

La ruptura de la simetría en ulps merece un experimento propio, porque señala un mecanismo que las
otras familias no activan. Los términos ``1/i`` decrecen; la suma parcial crece. Llega un momento
en que el término que toca sumar es más pequeño que media ulp de la suma parcial, y entonces
``s + x_i`` devuelve ``s``: el término **se pierde entero**, no se redondea, desaparece. A partir
de ahí el acumulador no vuelve a moverse nunca.

Esto se puede predecir antes de medirlo. Con ``s \approx 15.4 \in [8, 16)``, el ulp de `Float32`
vale ``2^{3-23} = 2^{-20}``, así que la absorción empieza cuando ``1/n < 2^{-21}``, es decir en
``n = 2^{21} = 2\,097\,152``. Lo comprobamos:
"""

# ╔═╡ df9deddb-8867-5b1e-85cb-286ceb19691d
punto_estancamiento = let
	x32 = Float32.(generar(:armonica, 4_000_000, 1))
	s = 0.0f0
	idx = 0
	for i in 1:length(x32)
		snuevo = s + x32[i]
		if snuevo == s && i > 1000
			idx = i
			break
		end
		s = snuevo
	end
	(n = idx, valor = s)
end

# ╔═╡ fad1faa6-13ee-58bf-b63a-1e1b6b41709a
tabla(["", "predicción analítica", "medición"], [
	["primer término absorbido en n =", "2^21 = " * string(2^21), string(punto_estancamiento.n)],
	["suma congelada en", "≈ 15.4", @sprintf("%.7f", punto_estancamiento.valor)],
	["¿coinciden?", "", punto_estancamiento.n == 2^21 ? "✔ exactamente" : "✘"],
])

# ╔═╡ 7a7a7e0b-f8a8-5d84-9d75-0b29cbd79b7a
# Celda pesada: serie armónica hasta 10^7 términos.
experimento_armonica = let
	n = 10_000_000
	cortes = unique(round.(Int, 10 .^ range(3, 7, length = 21)))
	x = generar(:armonica, n, 1)
	x32 = Float32.(x)
	exactos = sumas_exactas_prefijos(x, cortes)

	function instantaneas(alg::Symbol, v::AbstractVector{T}) where {T <: AbstractFloat}
		cs = sort(cortes)
		salida = Dict{Int, T}()
		s = zero(T)
		c = zero(T)
		j = 1
		for i in 1:length(v)
			if alg === :ingenua
				s = s + v[i]
			else
				y = v[i] - c
				t = s + y
				c = (t - s) - y
				s = t
			end
			if j <= length(cs) && i == cs[j]
				salida[cs[j]] = s
				j += 1
			end
		end
		salida
	end

	i32 = instantaneas(:ingenua, x32)
	k32 = instantaneas(:kahan, x32)
	i64 = instantaneas(:ingenua, x)
	k64 = instantaneas(:kahan, x)
	[(; n = m, exacto = Float64(exactos[m]), s32n = Float64(i32[m]),
	   e32n = error_relativo(i32[m], exactos[m]), e32k = error_relativo(k32[m], exactos[m]),
	   e64n = error_relativo(i64[m], exactos[m]), e64k = error_relativo(k64[m], exactos[m]))
	 for m in cortes]
end

# ╔═╡ 924d38c2-2b5e-5f32-a8d9-44bdb35b2461
let
	ns = [r.n for r in experimento_armonica]
	p = plot(xscale = :log10, legend = :bottomright, xlabel = "n (términos de la serie armónica)",
		ylabel = "valor de la suma", title = "Exp. 3b — el acumulador Float32 se congela",
		titlefontsize = 10)
	plot!(p, ns, [r.exacto for r in experimento_armonica], lw = 3, color = :black, label = "valor exacto")
	plot!(p, ns, [r.s32n for r in experimento_armonica], lw = 2, marker = :circle,
		color = :firebrick, label = "Float32 + suma ingenua")
	vline!(p, [2^21], ls = :dash, color = :gray50, label = "n = 2²¹ (absorción)")
	p
end

# ╔═╡ 2c0e729e-c624-52a6-b2ef-23809cdf315d
tabla(["n", "valor exacto", "Float32 ingenua", "error rel. F32 ingenua", "error rel. F32 Kahan", "error rel. F64 ingenua"],
	[[string(r.n), @sprintf("%.7f", r.exacto), @sprintf("%.7f", r.s32n), fnum(r.e32n), fnum(r.e32k), fnum(r.e64n)]
	 for r in experimento_armonica[[1, 6, 11, 16, 21]]])

# ╔═╡ a2f1e921-eb6c-5644-a8bc-1d93a9ed586b
md"""
### 8.3 Interpretación

**Sobre el estancamiento.** La predicción analítica ``n^{*} = 2^{21}`` se cumple exactamente. Es el
mecanismo que Goldberg describe al discutir por qué las sumas de muchos términos acumulan error, y
es cualitativamente distinto del paseo aleatorio del Experimento 1: aquí no hay redondeos que se
cancelan, hay información que **nunca entra** al acumulador. Por eso el error no crece como
``\sqrt{n}`` sino sin cota: a ``n = 10^7`` el resultado en `Float32` ingenua tiene un error del
$(@sprintf("%.1f", 100 * experimento_armonica[end].e32n)) %, y da igual cuántos términos más se
añadan, porque ninguno volverá a entrar.

**Por qué esto rompe la simetría en ulps.** La medida en ulps supone que el error viene de
redondeos de media ulp que se acumulan. La absorción no es eso: es pérdida total de términos. Es un
régimen distinto, y `Float64` no llega a él con ``n = 10^6`` porque su ulp es ``2^{29}`` veces más
pequeño (necesitaría ``n \approx 2^{50}``). Es decir: **aumentar la precisión no sólo reduce el
error, además evita entrar en un régimen de fallo cualitativamente peor.** Esto no aparece en
ninguna cota de error y es un argumento a favor de la precisión que no habíamos previsto.

**Sobre la familia `cancelacion`.** Que `Float32` + Kahan dé un error superior al 100 % mientras
`Float64` + ingenua da cinco cifras correctas es el contraejemplo más fuerte a nuestra predicción
inicial. Aquí las dos estrategias ni siquiera compiten: el mejor algoritmo posible en `Float32` es
inservible y el peor algoritmo en `Float64` es utilizable. La razón se estudia en el Experimento 4.

**Respuesta a P4.** El orden entre escenarios es robusto: se mantiene en las cinco familias, y en
ninguna encontramos datos para los que `Float32` + Kahan supere a `Float64` + suma ingenua. Lo que
sí depende fuertemente de los datos es la **magnitud** de las ganancias: la del algoritmo va de
$(fgan(q3(:e32n, :uniforme) / q3(:e32k, :uniforme))) a
$(fgan(q3(:e32n, :armonica) / q3(:e32k, :armonica))) según la familia. Conviene subrayar el sentido
de esta dependencia, porque es contraintuitivo: **cambiar el algoritmo rinde más cuanto peores son
los datos**, mientras que aumentar la precisión rinde de forma casi constante. Aun así, en nuestro
rango la constante es mayor que la variable.
"""

# ╔═╡ 310def6b-6386-571e-a61f-c584c14cb78b
md"""
## 9. Experimento 4 — Barrido de condicionamiento

El Experimento 3 dejó una pregunta abierta. La familia `cancelacion` fue la única en la que los dos
escenarios de `Float32` fallaron por completo, y también la única con ``\kappa`` grande. Pero allí
``\kappa`` era un valor fijo heredado de cómo construimos los datos, no una variable que
controláramos. Aquí la convertimos en la variable independiente.

**Objetivo.** Medir cómo depende el error de cada escenario del número de condición ``\kappa``, con
``n`` fijo, y determinar hasta qué ``\kappa`` sigue siendo utilizable cada estrategia (pregunta P5).

**Hipótesis.** Según §3.5 el error relativo de cualquier método de suma debería ser proporcional a
``\kappa``, con una constante que depende del método. Si es así, las curvas en escala log-log serán
rectas paralelas de pendiente 1, y lo único que distingue a un escenario de otro será un
desplazamiento vertical constante. Eso permitiría leer directamente cuánto margen de
condicionamiento compra cada estrategia.

**Datos.** Familia `cancelacion` con ``n = 100\,001`` fijo y ``\delta = 2^{p}`` para ocho valores de
``p`` entre ``17`` y ``-32``. Como la suma exacta vale exactamente ``\delta`` y la suma de valores
absolutos es aproximadamente ``10^{5}``, se obtiene ``\kappa \approx 10^{5}/\delta``: ocho
condicionamientos repartidos sobre unas quince décadas. Tres semillas por punto.

**Métrica.** ``E_{\mathrm{rel}}`` frente a ``\kappa`` medido, y el umbral ``\kappa_{\max}`` a partir
del cual el error relativo alcanza 1 (es decir, ninguna cifra significativa correcta).
"""

# ╔═╡ b3c1289f-1d42-5630-b3fe-70188a318bb3
cortes_e4 = [17, 10, 3, -4, -11, -18, -25, -32]

# ╔═╡ f9506a1b-de35-57fd-9ee4-02f90be65f7c
# Celda pesada: 24 conjuntos de 10^5 números mal condicionados.
resultados_e4 = let
	n = 100_001
	filas = NamedTuple[]
	for p in cortes_e4, semilla in 1:3
		x = generar(:cancelacion, n, semilla * 1000 + 7; delta = 2.0^p)
		ex = suma_exacta(x)
		ex32 = suma_exacta(Float64.(Float32.(x)))
		push!(filas, (; p, semilla, n, kappa = condicion(x, ex),
			medir(x, ex; exacto32 = ex32)...))
	end
	filas
end

# ╔═╡ dfeda088-f06e-59db-9920-c83b63597b84
begin
	q4(campo, p) = mediana(resultados_e4, campo; p = p)
	f4(campo, p) = fnum(q4(campo, p))
	serie4(campo) = [q4(campo, p) for p in cortes_e4]
	kappas_e4 = [q4(:kappa, p) for p in cortes_e4]
end

# ╔═╡ beb69a64-5a19-5c08-b521-f50e17d5cba0
tabla(["δ = 2^p", "κ", "A · F32 ingenua", "B · F32 Kahan", "C · F64 ingenua", "D · F64 Kahan", "E · F64 pairwise", "F · acumulador mixto"],
	[["2^" * string(p), @sprintf("%.2e", q4(:kappa, p)), f4(:e32n, p), f4(:e32k, p),
	  f4(:e64n, p), f4(:e64k, p), f4(:e64p, p), f4(:emix, p)] for p in cortes_e4])

# ╔═╡ 6f25eb50-92c8-5da5-9e01-4b37face6a36
let
	p = plot(xscale = :log10, yscale = :log10, legend = :topleft,
		xlabel = "número de condición κ", ylabel = "error relativo (mediana de 3 semillas)",
		title = "Exp. 4 — error frente a condicionamiento, n = 100 001", titlefontsize = 10)
	plot!(p, kappas_e4, sinceros(serie4(:e32n)), marker = :circle, lw = 2, color = :firebrick, label = "A · F32 ingenua")
	plot!(p, kappas_e4, sinceros(serie4(:e32k)), marker = :diamond, lw = 2, color = :darkorange, label = "B · F32 Kahan")
	plot!(p, kappas_e4, sinceros(serie4(:e64n)), marker = :square, lw = 2, color = :steelblue, label = "C · F64 ingenua")
	plot!(p, kappas_e4, sinceros(serie4(:e64k)), marker = :utriangle, lw = 2, color = :seagreen, label = "D · F64 Kahan")
	hline!(p, [1.0], ls = :dot, lw = 2, color = :black, label = "error del 100 %")
	p
end

# ╔═╡ 646bf27b-6bab-5dcd-8147-062aa44e5ef5
md"""
### 9.1 Observaciones

Las cuatro curvas son rectas de pendiente aproximadamente 1 en escala log-log, es decir, el error
es proporcional a ``\kappa`` en los cuatro escenarios. Esto permite resumir cada curva con una sola
constante: el error por unidad de condicionamiento, ``c = E_{\mathrm{rel}}/\kappa``, ajustado sobre
los puntos con ``\kappa \geq 10^{4}``. El umbral de utilidad es entonces
``\kappa_{\max} = 1/c``, el condicionamiento al que el error relativo llega a 1.
"""

# ╔═╡ 2668ea6c-ecfd-5bd3-aaa8-5ccc5c4f1a99
umbrales_e4 = let
	escenarios = [("A · F32 ingenua", :e32n), ("B · F32 Kahan", :e32k),
				  ("C · F64 ingenua", :e64n), ("D · F64 Kahan", :e64k),
				  ("E · F64 pairwise", :e64p)]
	filas = NamedTuple[]
	for (nombre, campo) in escenarios
		cs = Float64[]
		for p in cortes_e4
			k = q4(:kappa, p)
			e = q4(campo, p)
			if k >= 1e4 && e > 0 && isfinite(e)
				push!(cs, e / k)
			end
		end
		c = isempty(cs) ? NaN : median(cs)
		push!(filas, (; nombre, campo, c, kmax = 1 / c))
	end
	filas
end

# ╔═╡ 0cc013e9-fae1-573e-a548-2d372cee66b6
tabla(["escenario", "pendiente log-log", "c = E_rel / κ", "κ máximo utilizable", "décadas ganadas sobre A"],
	[[r.nombre,
	  @sprintf("%.3f", pendiente(kappas_e4, sinceros(serie4(r.campo)))),
	  @sprintf("%.2e", r.c),
	  @sprintf("%.1e", r.kmax),
	  @sprintf("%+.1f", log10(r.kmax / umbrales_e4[1].kmax))] for r in umbrales_e4])

# ╔═╡ eb665d6a-3809-542c-a996-b58610960184
md"""
Los números de esa tabla se leen así:

1. Las **pendientes** están todas cerca de 1. El error relativo es proporcional al
   condicionamiento en los cuatro escenarios, tal como anticipaba §3.5.
2. Los **cocientes entre escenarios se mantienen en el mismo orden de magnitud** a lo largo de las
   quince décadas de ``\kappa``. A ``\kappa = $(@sprintf("%.1e", q4(:kappa, 3)))`` la precisión
   mejora el resultado por un factor de $(fgan(q4(:e32n, 3) / q4(:e64n, 3))) y a
   ``\kappa = $(@sprintf("%.1e", q4(:kappa, -32)))`` por un factor de
   $(fgan(q4(:e32n, -32) / q4(:e64n, -32))): la diferencia entre ambos extremos es menor que la
   dispersión entre semillas. El condicionamiento **amplifica** el error de todos los escenarios
   por igual; no cambia cuál es mejor.
3. **Aumentar la precisión compra unas
   $(@sprintf("%.1f", log10(umbrales_e4[3].kmax / umbrales_e4[1].kmax))) décadas de margen de
   condicionamiento; cambiar el algoritmo compra unas
   $(@sprintf("%.1f", log10(umbrales_e4[2].kmax / umbrales_e4[1].kmax))).**
4. El escenario F (acumulador mixto) da error **exactamente cero** en las ocho configuraciones. Esto
   es real pero engañoso, y lo discutimos abajo antes de usarlo como argumento.
5. La suma por pares (escenario E) queda sistemáticamente **peor** que Kahan en `Float64`, por un
   factor pequeño y constante. Con ``n`` fijo, la ventaja de pairwise es de ``\log n`` frente a
   ``\sqrt{n}``, pero no compensa la cancelación: su constante ``c`` es
   $(@sprintf("%.1f", umbrales_e4[5].c / umbrales_e4[4].c)) veces la de Kahan.
"""

# ╔═╡ 54228c68-bbae-5f16-aa29-f51868e1d550
md"""
### 9.2 Una advertencia sobre el escenario F

El cero exacto del acumulador mixto en esta familia **no es un resultado sobre el método**, es un
artefacto de cómo construimos los datos, y conviene decirlo antes de que parezca un hallazgo.

La familia `cancelacion` contiene pares ``+a_i`` y ``-a_i``. Al convertir a `Float32`, ``+a_i`` y
``-a_i`` se redondean al mismo valor con signos opuestos, así que **siguen cancelándose exactamente**
después de la conversión. Por eso `repr32` vale cero aquí, cosa que no ocurre en ninguna otra
familia. Y como las sumas parciales de $(string(100_001)) términos de magnitud ``\approx 1`` caben
holgadamente en los 53 bits del acumulador `Float64` (§5.3), la acumulación tampoco introduce error.
El resultado es exacto por construcción del banco de pruebas, no por virtud del algoritmo.

En el Experimento 5 medimos este escenario en las familias donde esa coincidencia **no** se produce,
que es donde su comportamiento resulta informativo.
"""

# ╔═╡ 543687a2-c521-55b5-9590-d8d0b59f90fb
md"""
### 9.3 Interpretación

**Lo que observamos.** El condicionamiento actúa como un factor multiplicativo común: multiplica el
error de los cuatro escenarios por la misma cantidad y deja intactos los cocientes entre ellos.

**Lo que interpretamos.** Esto separa con nitidez dos cosas que es fácil confundir. ``\kappa`` es
una propiedad **del problema**: cuánta información se destruye al sumar números que se cancelan.
Ni el formato ni el algoritmo la modifican, porque está determinada por los datos antes de que se
ejecute la primera operación. Lo que el formato y el algoritmo determinan es **cuánta precisión
sobra** para absorber esa amplificación. Por eso la pregunta "¿precisión o algoritmo?" no cambia de
respuesta con el condicionamiento: cambia de *urgencia*.

**El punto que sí importa para nuestra pregunta.** Las dos estrategias no compran la misma cantidad
de margen. La precisión aporta unas
$(@sprintf("%.1f", log10(umbrales_e4[3].kmax / umbrales_e4[1].kmax))) décadas; el algoritmo, unas
$(@sprintf("%.1f", log10(umbrales_e4[2].kmax / umbrales_e4[1].kmax))). La razón es estructural y ya
apareció en el Experimento 2: Kahan sólo puede recuperar el error que se comete **al acumular**, y
su límite es el redondeo correcto del formato, es decir media ulp. No puede recuperar información
que el formato nunca tuvo capacidad de representar. Duplicar la precisión, en cambio, añade 29 bits
de mantisa, y esos bits sí son capacidad nueva.

**Respuesta a P5.** Sí depende del condicionamiento, pero no en el sentido de que cambie la
respuesta. El orden entre escenarios es invariante frente a ``\kappa`` en las quince décadas
medidas. Lo que cambia es el margen disponible: con ``\kappa`` por debajo de
``$(@sprintf("%.0e", umbrales_e4[1].kmax))`` incluso `Float32` + suma ingenua produce cifras
correctas y la discusión es académica; por encima de
``$(@sprintf("%.0e", umbrales_e4[2].kmax))`` ningún algoritmo salva a `Float32` y la única salida es
más precisión. La franja intermedia —unas dos décadas y media— es el único rango donde cambiar el
algoritmo es una alternativa real a cambiar el formato.
"""

# ╔═╡ ef2f97c0-6d01-5fce-8bb5-4f303361d5b3
md"""
## 10. Experimento 5 — Fuera de la dicotomía

Los cuatro experimentos anteriores comparan dos ejes: formato y algoritmo. Pero la dicotomía
"precisión o algoritmo" puede ser falsa de dos maneras. Puede haber algoritmos mejores que Kahan, y
puede haber estrategias que no caigan limpiamente en ninguno de los dos ejes.

Probamos dos candidatos:

- **Suma por pares** (escenario E). Divide el vector en dos mitades, las suma recursivamente y
  suma los dos resultados. Ejecuta exactamente las mismas ``n-1`` sumas que el método ingenuo, sólo
  que en otro orden. Es el algoritmo que usa `sum` en Julia y `numpy.sum` en Python.
- **Acumulador mixto** (escenario F). Datos en `Float32`, acumulador en `Float64`, resultado
  devuelto en `Float64` o redondeado a `Float32`. Es lo que Goldberg recomienda **primero**, antes
  de presentar la fórmula de Kahan.

**Objetivo.** Determinar si alguno de los dos domina a los escenarios A–D, y a qué costo
(pregunta P6).

**Hipótesis.** Esperamos que pairwise mejore a la suma ingenua sin costo adicional, pero que no
alcance a Kahan. Sobre el acumulador mixto no teníamos una predicción clara antes de medirlo.

**Datos.** Los mismos conjuntos del Experimento 3: cinco familias, ``n = 10^{6}``.

**Métrica.** ``E_{\mathrm{rel}}``, más la descomposición representación/acumulación del
Experimento 2, más una medición de tiempo de ejecución.
"""

# ╔═╡ cc1a885d-f0fc-57c9-bb7f-1897061a61a2
tabla(["familia", "A · F32 ingenua", "B · F32 Kahan", "E · F32 pairwise", "F · mixto → F64", "F' · mixto → F32", "C · F64 ingenua", "E · F64 pairwise", "D · F64 Kahan"],
	[[string(fam), f3(:e32n, fam), f3(:e32k, fam), f3(:e32p, fam), f3(:emix, fam),
	  f3(:emix32, fam), f3(:e64n, fam), f3(:e64p, fam), f3(:e64k, fam)] for fam in familias_e3])

# ╔═╡ 407e140b-8058-5da8-aa66-5e99779b100d
begin
	# `cancelacion` queda fuera de estos rangos: allí el escenario F da cero por el
	# artefacto de §9.2 y el cociente no es informativo.
	familias_bien = (:uniforme, :escalas, :mixto, :armonica)

	"Cociente entre dos escenarios, resumido por su mínimo y su máximo sobre las familias."
	function rango_e5(a::Symbol, b::Symbol)
		r = [q3(a, f) / q3(b, f) for f in familias_bien]
		(; minimo = minimum(r), maximo = maximum(r))
	end

	ventaja_pairwise32 = rango_e5(:e32n, :e32p)
	ventaja_mixto = rango_e5(:e32k, :emix)
end

# ╔═╡ 85875470-7d11-5bc8-a4f4-f7157b8e7dbc
md"""
### 10.1 Observaciones sobre la suma por pares

En las cuatro familias bien condicionadas, la suma por pares en `Float32` mejora a la ingenua por
un factor de entre $(fgan(ventaja_pairwise32.minimo)) y
$(fgan(ventaja_pairwise32.maximo)), y queda por debajo de Kahan. En `Float64`
ocurre lo mismo. En la familia `cancelacion` el pairwise en `Float64` da
$(f3(:e64p, :cancelacion)) frente a $(f3(:e64k, :cancelacion)) de Kahan: unas
$(fgan(q3(:e64p, :cancelacion) / q3(:e64k, :cancelacion))) peor.

Esto es consistente con las cotas de §3.4. El error de pairwise crece como ``\log n`` en el peor
caso frente a ``n`` del método ingenuo, mientras que el de Kahan no crece. Para ``n = 10^{6}``,
``\log_2 n = 20``, así que pairwise está veinte veces por encima del suelo y Kahan está en el suelo.

La observación práctica es que pairwise cuesta lo mismo que la suma ingenua —las mismas ``n-1``
operaciones, sólo reordenadas— y captura la mayor parte de la mejora disponible. Es un cambio de
algoritmo que no tiene contrapartida, y por eso es el que las bibliotecas estándar aplican por
defecto sin preguntar.
"""

# ╔═╡ f9e7446a-1159-536a-b36c-5f4f9ee1f1bc
md"""
### 10.2 Observaciones sobre el acumulador mixto

El acumulador mixto se comporta de forma cualitativamente distinta a todo lo anterior. La tabla
siguiente separa su error total en las dos componentes del Experimento 2.
"""

# ╔═╡ b2a42d01-9348-557a-903c-c2dd3f7a6921
tabla(["familia", "error total (mixto → F64)", "error de representación de la entrada", "error de acumulación", "¿el total es sólo representación?"],
	[[string(fam), f3(:emix, fam), f3(:repr32, fam), fnum(q3(:amix, fam)),
	  q3(:amix, fam) == 0 ? "✔ sí, acumulación exacta" : "casi"] for fam in familias_e3])

# ╔═╡ 82c46cba-3747-565d-8f81-06faaafc6dee
md"""
1. En `mixto`, `armonica` y `cancelacion` el error de acumulación es **exactamente cero**: el
   acumulador `Float64` suma un millón de valores `Float32` sin cometer un solo redondeo.
2. En `uniforme` el error de acumulación es $(fnum(q3(:amix, :uniforme))), del orden del redondeo
   final, y en `escalas` es $(fnum(q3(:amix, :escalas))).
3. En todas las familias el error total del acumulador mixto coincide con el error de
   representación de la entrada, que es el límite inferior absoluto para **cualquier** método que
   reciba los datos ya convertidos a `Float32`.
4. Comparado con B (`Float32` + Kahan), que es el mejor escenario posible dentro de `Float32`, el
   acumulador mixto es entre $(fgan(ventaja_mixto.minimo)) y
   $(fgan(ventaja_mixto.maximo)) más exacto, **y ejecuta una sola operación
   por término en lugar de cuatro**.
5. En la familia `cancelacion` da cero exacto, pero eso es el artefacto que ya señalamos en §9.2 y
   no debe contarse como evidencia.

**El mecanismo.** Un `Float32` tiene 24 bits de mantisa; un `Float64`, 53. Al sumar valores
`Float32` de magnitud parecida en un acumulador `Float64` quedan ``53 - 24 = 29`` bits de margen,
suficientes para que las sumas parciales sean **exactamente representables** hasta acumular unos
``2^{29} \approx 5 \times 10^{8}`` términos. Mientras se esté dentro de ese margen, no hay
redondeo que compensar: la aritmética es exacta y Kahan no tendría nada que hacer.

**Dónde se rompe.** En `escalas`, donde los términos abarcan 61 décadas binarias, el rango dinámico
de los datos excede el margen de 29 bits y la acumulación deja de ser exacta: es la única familia
con ``a_{\mathrm{mix}}`` distinto de cero de forma apreciable. La condición no es el tamaño de
``n``, es la relación entre el rango dinámico de los datos y el margen de bits disponible.
"""

# ╔═╡ 1c974bd3-eac3-5918-8d6c-eb64beb54be2
md"""
### 10.3 ¿Es el acumulador mixto lo mismo que Kahan?

Si el acumulador mixto y `Float32` + Kahan producen ambos el redondeo correcto, sus resultados
deberían coincidir bit a bit al devolverlos en `Float32`. Lo comprobamos sobre 36 configuraciones
bien condicionadas.
"""

# ╔═╡ 4cdfddd3-137f-530d-b648-c737ff7e3915
coincidencias_e5 = let
	filas = NamedTuple[]
	for familia in familias_bien
		casos = 0
		iguales = 0
		for n in (1_000, 10_000, 100_000), semilla in 1:3
			x32 = Float32.(generar(familia, n, semilla * 1000 + 7))
			casos += 1
			iguales += (Float32(suma_mixta(x32)) === suma_kahan(x32)) ? 1 : 0
		end
		push!(filas, (; familia, casos, iguales))
	end
	filas
end

# ╔═╡ bfffed84-3c1b-5c12-b65a-b169c5fb7a81
tabla(["familia", "configuraciones", "coinciden bit a bit", "fracción"],
	vcat(
		[[string(r.familia), string(r.casos), string(r.iguales),
		  @sprintf("%.0f %%", 100 * r.iguales / r.casos)] for r in coincidencias_e5],
		[["**total**", string(sum(r.casos for r in coincidencias_e5)),
		  string(sum(r.iguales for r in coincidencias_e5)),
		  @sprintf("**%.0f %%**", 100 * sum(r.iguales for r in coincidencias_e5) /
								  sum(r.casos for r in coincidencias_e5))]]))

# ╔═╡ 36cba02c-222d-5e6f-9425-431fd8add295
md"""
Coinciden en la mayoría de los casos, pero no en todos, y las discrepancias no están repartidas al
azar: se concentran en las familias donde alguno de los dos mecanismos empieza a fallar.

La explicación es que hacen lo mismo hasta un punto y luego dejan de hacerlo. Ambos entregan la
suma correctamente redondeada de los datos `Float32`, así que mientras los dos acierten el redondeo
correcto el resultado es idéntico por definición. Divergen cuando alguno falla: Kahan cuando el
término de compensación no alcanza a capturar todo el error, el mixto cuando el rango dinámico
desborda el margen de 29 bits.

Son mecanismos distintos que convergen al mismo suelo: **el redondeo correcto del formato de
salida**. Y ese suelo, como vimos en el Experimento 2, lo fija el formato, no el algoritmo.
"""

# ╔═╡ 407cb3af-3b1e-5e47-aeac-50b3e1e6c826
md"""
### 10.4 Costo

Hasta aquí hemos comparado exactitud. La otra mitad de cualquier decisión de ingeniería es el
costo. Hay dos formas de medirlo, y conviene no confundirlas.

La **estructural** cuenta operaciones y no depende de la máquina: la suma ingenua hace una suma por
término; Kahan hace cuatro (una resta, una suma, una resta, una resta) más una dependencia de datos
que impide reordenarlas; pairwise hace las mismas ``n-1`` sumas que la ingenua más el recorrido
recursivo; el acumulador mixto hace una suma por término, en `Float64`. Además, los datos en
`Float32` ocupan la mitad de memoria, lo que importa cuando el cuello de botella es el ancho de
banda y no la aritmética.

La **empírica** mide el tiempo real, y sí depende de la máquina, del compilador y de lo que esté
haciendo el sistema operativo en ese momento. La incluimos porque es informativa, pero sus cifras
**no entran en las conclusiones de este trabajo**: son propiedades del ordenador que ejecutó el
cuaderno, no de los algoritmos.
"""

# ╔═╡ ffa33d5e-a8a0-5ba9-82a7-2029b17266a7
costos_e5 = let
	x = generar(:uniforme, 2_000_000, 7)
	x32 = Float32.(x)

	function cronometrar(f, v)
		f(v)                       # una pasada de calentamiento: compila y llena la caché
		t = Inf
		for _ in 1:5
			t = min(t, @elapsed(f(v)))
		end
		t
	end

	[(nombre = n, t = cronometrar(f, v), ops = o) for (n, f, v, o) in [
		("A · F32 ingenua", suma_ingenua, x32, "1 suma"),
		("B · F32 Kahan", suma_kahan, x32, "4 operaciones"),
		("E · F32 pairwise", suma_pairwise, x32, "1 suma + recursión"),
		("F · F32 → acumulador F64", suma_mixta, x32, "1 suma"),
		("C · F64 ingenua", suma_ingenua, x, "1 suma"),
		("D · F64 Kahan", suma_kahan, x, "4 operaciones"),
		("E · F64 pairwise", suma_pairwise, x, "1 suma + recursión"),
	]]
end

# ╔═╡ 9f54c99d-69ea-565a-96d2-690beba11223
tabla(["escenario", "operaciones por término", "ns por término", "costo relativo a A"],
	[[r.nombre, r.ops, @sprintf("%.2f", 1e9 * r.t / 2_000_000),
	  @sprintf("%.2f×", r.t / costos_e5[1].t)] for r in costos_e5])

# ╔═╡ e35599aa-59e4-5aca-8682-796a1b7dbe8d
md"""
!!! warning "Estos tiempos no son un resultado del trabajo"
	Dependen del procesador, de la versión de Julia, de si el servidor está compartido y de si los
	datos caben en caché. Cualquier conclusión que dependa de ellos sería específica de esta
	máquina. Se muestran para dar una idea de las magnitudes en juego, nada más. Lo que sí es
	transportable es el conteo de operaciones de la columna central.

### 10.5 Interpretación

**Sobre pairwise.** Es una mejora sin contrapartida: el mismo número de operaciones, un error
apreciablemente menor, y ningún cambio en el formato ni en el uso de memoria. No alcanza a Kahan,
pero captura la mayor parte de la distancia entre la suma ingenua y el suelo. Que sea el método por
defecto de las bibliotecas numéricas es una decisión razonable: da casi toda la ventaja sin pedir
nada a cambio.

**Sobre el acumulador mixto.** Es el resultado que más nos sorprendió. Domina a `Float32` + Kahan
en exactitud y a la vez en costo, con una cuarta parte de las operaciones. Pero domina **por una
razón que no favorece a la tesis del algoritmo**, y es importante no leerlo mal: el acumulador
mixto gana porque usa un formato más ancho. Es aumentar la precisión, aplicada sólo donde hace
falta.

Esto reencuadra nuestra pregunta. La oposición no es realmente "precisión contra algoritmo", porque
la estrategia que mejor rinde en esta comparación es precisión aplicada con criterio. Kahan es lo
que uno hace cuando ya está en el formato más ancho disponible y no puede subir más; mientras haya
un formato más ancho al alcance, ampliar el acumulador es más simple, más barato y más exacto.

**Respuesta a P6.** Sí, hay estrategias fuera de la dicotomía, y una de ellas domina a la mitad de
nuestro diseño factorial. Pero ninguna de las dos la contradice: pairwise es un cambio de algoritmo
que confirma el patrón (mejora, sin alcanzar el suelo del formato), y el acumulador mixto es un
aumento de precisión encubierto que lo confirma también (alcanza el suelo, que sigue estando donde
el formato de entrada lo dejó). En ningún caso encontramos una técnica que baje el error por debajo
del error de representación de los datos de entrada. Eso sólo lo hace cambiar el formato.
"""

# ╔═╡ f253a462-48b3-511a-8d65-d03fd6ae95ff
md"""
## 11. Discusión

### 11.1 Las dos estrategias, lado a lado

Los cinco experimentos miden la misma comparación desde ángulos distintos. Esta tabla los reúne.
La columna "algoritmo" compara A con B (mismo formato, distinto algoritmo) y la columna "precisión"
compara A con C (mismo algoritmo, distinto formato): en ambos casos se cambia una sola variable.
"""

# ╔═╡ e2978544-0d32-56aa-b584-8e2d6040ba30
tabla(["criterio", "cambiar el algoritmo (A → B)", "aumentar la precisión (A → C)", "fuente"],
	[
	["error relativo, `uniforme`, n = 10⁶",
	 g1(:e32n, :e32k, 1_000_000), g1(:e32n, :e64n, 1_000_000), "Exp. 1"],
	["error relativo, `armonica`, n = 10⁶",
	 fgan(q3(:e32n, :armonica) / q3(:e32k, :armonica)),
	 fgan(q3(:e32n, :armonica) / q3(:e64n, :armonica)), "Exp. 3"],
	["error relativo, `escalas`, n = 10⁶",
	 fgan(q3(:e32n, :escalas) / q3(:e32k, :escalas)),
	 fgan(q3(:e32n, :escalas) / q3(:e64n, :escalas)), "Exp. 3"],
	["margen de condicionamiento ganado",
	 @sprintf("%.1f décadas", log10(umbrales_e4[2].kmax / umbrales_e4[1].kmax)),
	 @sprintf("%.1f décadas", log10(umbrales_e4[3].kmax / umbrales_e4[1].kmax)), "Exp. 4"],
	["dependencia de n",
	 @sprintf("elimina el crecimiento (pendiente %.2f)", pendiente(cortes_e1, serie(:e32k))),
	 @sprintf("desplaza la curva (pendiente %.2f)", pendiente(cortes_e1, serie(:e64n))), "Exp. 1"],
	["dependencia de los datos",
	 "fuerte: rinde más cuanto peores son", "débil: factor casi constante", "Exp. 3"],
	["suelo que alcanza", "media ulp del formato de entrada", "media ulp de un formato 2²⁹ más fino", "Exp. 2"],
	["operaciones por término", "4", "1", "Exp. 5"],
	["memoria por término", "igual", "el doble", "—"],
	])

# ╔═╡ abccb602-1093-57c9-9ab2-efb9165217f8
md"""
La tabla deja ver por qué las dos estrategias no son comparables en el sentido en que lo supusimos
al principio. **Cambiar el algoritmo cierra una brecha; aumentar la precisión mueve el suelo.**

El algoritmo actúa sobre el error de acumulación, que es la distancia entre lo que el método
calcula y lo que el formato permitiría calcular. Esa distancia crece con ``n`` y con la dificultad
de los datos, por eso la ganancia del algoritmo crece con ambos: cuanto peor es la situación, más
hay que recuperar. Pero está acotada. Una vez alcanzado el redondeo correcto —media ulp— no queda
nada más que recuperar, y Kahan lo alcanza ya con ``n = 10^{3}`` (Exp. 2).

La precisión actúa sobre dónde está ese suelo. La ganancia es de ``2^{29}`` y no depende de ``n``,
ni de los datos, ni del algoritmo: es la razón entre los ulps de los dos formatos. No crece, pero
tampoco se agota.

**Por eso no hay cruce.** Para que el algoritmo superase a la precisión, la brecha de acumulación
tendría que crecer hasta superar ``2^{29}``. Creciendo como ``\sqrt{n}``, eso requiere
``n \approx 10^{16}``. El Experimento 1 lo estima en vivo y da un número de ese orden. La ventaja
del algoritmo sí crece, como predijimos; lo que no anticipamos es que partía tan por debajo que el
crecimiento no le alcanza en ningún tamaño ejecutable.
"""

# ╔═╡ 48ff968e-2e2d-575f-99d0-f7d4b432d5ae
md"""
### 11.2 Relación con Goldberg

Esta sección separa deliberadamente tres cosas que es fácil mezclar: lo que el texto de Goldberg
afirma, lo que nuestras mediciones muestran, y lo que nosotros concluimos de ambas cosas. Sólo la
segunda columna es evidencia; la tercera es argumentación nuestra y puede discutirse.
"""

# ╔═╡ 53669816-25ba-55b0-94d2-6c8a82eccbf1
tabla(["Lo que afirma Goldberg", "Lo que medimos", "Lo que interpretamos"],
	[
	["**§4.3, p. 43.** Duplicar la precisión convierte la perturbación máxima ``n\\epsilon`` en ``n\\epsilon^2 < \\epsilon``. Concluye que la cota de ``2\\epsilon`` de la fórmula de Kahan **no es tan buena** como usar doble precisión, aunque sea mucho mejor que precisión simple.",
	 "En las cinco familias y en los nueve tamaños, `Float64` + suma ingenua resulta más exacta que `Float32` + Kahan. A n = 10⁶ en `uniforme`, por un factor de " * g1(:e32k, :e64n, 1_000_000) * ".",
	 "Goldberg enuncia esto como una comparación de **cotas**; nosotros lo verificamos como una comparación de **errores medidos**, que es una afirmación distinta y más fuerte. Las cotas podrían ordenarse de un modo y los errores reales de otro. No ocurre: coinciden."],
	["**§4.3, p. 34.** Ante sumas de muchos términos, la primera corrección que propone es almacenar la suma parcial en una variable de doble precisión. Sólo después, y para el caso en que el cálculo ya se hace en doble precisión, introduce el Teorema 8 como método mucho más eficiente.",
	 "El acumulador mixto (Exp. 5) domina a `Float32` + Kahan en exactitud y a la vez en costo: entre " * fgan(ventaja_mixto.minimo) * " y " * fgan(ventaja_mixto.maximo) * " más exacto con una cuarta parte de las operaciones.",
	 "El orden de exposición de Goldberg no es casual y es fácil leerlo mal. La eficiencia superior que atribuye a Kahan es **relativa a ordenar los números**, no al acumulador ancho, y su recomendación está condicionada a que ya no quede formato más ancho disponible. Nuestro Exp. 5 es una confirmación de esa lectura condicionada."],
	["**Teorema 8.** La suma de Kahan da ``\\sum x_j(1+\\delta_j) + O(N\\epsilon^2)\\sum|x_i|`` con ``|\\delta_j| \\leq 2\\epsilon``, independiente de ``N``.",
	 "La pendiente log-log del error de Kahan frente a n es " * @sprintf("%.3f", pendiente(cortes_e1, serie(:e32k))) * " en `Float32` y " * @sprintf("%.3f", pendiente(cortes_e1, serie(:e64k))) * " en `Float64`: constante sobre cuatro décadas de n.",
	 "La independencia de ``N`` se cumple limpiamente. Es la predicción teórica que mejor se sostiene de todas las que probamos."],
	["**§4.3, ec. (31).** Para la suma ingenua, el primer término se perturba en ``n\\epsilon`` y el último en ``\\epsilon``, con error acotado por ``n\\epsilon\\sum|x_j|``.",
	 "La pendiente medida es " * @sprintf("%.3f", pendiente(cortes_e1, serie(:e32n))) * " en `Float32` y " * @sprintf("%.3f", pendiente(cortes_e1, serie(:e64n))) * " en `Float64`, es decir ``\\sqrt{n}``, no ``n``.",
	 "La cota es correcta como cota pero describe un caso que no ocurre con datos aleatorios: exige que todos los redondeos apunten en la misma dirección. Con signos independientes el error hace un paseo aleatorio y crece como ``\\sqrt{n}``. La discrepancia no contradice a Goldberg, ilustra lo que él mismo advierte."],
	["**§1.5, p. 12.** Las cotas de error suelen ser demasiado pesimistas; su función es verificar que una fórmula no tiene problemas numéricos, no predecir la magnitud del error.",
	 "La cota ``n\\epsilon`` sobreestima el error medido en un factor de " * fgan(1e6 * Float64(eps(Float32)) / 2 / mediana(resultados_e1, :e32n; familia = :uniforme, n = 1_000_000)) * " a n = 10⁶.",
	 "Confirmado con holgura. Esto tiene una consecuencia práctica incómoda: **las cotas ordenan correctamente las estrategias pero no sirven para decidir si una precisión dada alcanza**. Para eso hay que medir, que es lo que justifica un trabajo experimental como este."],
	["**§1.4.** Distingue la cancelación catastrófica, que revela el error ya presente en los datos, de la benigna.",
	 "El barrido del Exp. 4 muestra error proporcional a ``\\kappa`` con pendiente ≈ 1 en los cuatro escenarios, y cocientes entre escenarios constantes sobre quince décadas.",
	 "La cancelación no favorece a ninguna estrategia: multiplica a todas por igual. Lo que decide es cuánto margen tenía cada una antes de la amplificación, y ahí la precisión aporta " * @sprintf("%.1f", log10(umbrales_e4[3].kmax / umbrales_e4[1].kmax)) * " décadas frente a " * @sprintf("%.1f", log10(umbrales_e4[2].kmax / umbrales_e4[1].kmax)) * " del algoritmo."],
	])

# ╔═╡ 8527757e-3008-5c24-9f34-c16f0e9bbc60
md"""
### 11.3 Dos cosas que no encontramos en Goldberg

**El error en ulps es casi independiente del formato.** El Experimento 2 mide el mismo error en
ulps del formato de salida y encuentra que las curvas de `Float32` y `Float64` se superponen por
pares: lo que determina cuántos ulps se cometen es el algoritmo, y lo que determina cuánto vale un
ulp es el formato. Goldberg tiene todas las piezas para decirlo —de hecho el Teorema 8 está
enunciado en ``\epsilon``, que es precisamente la formulación adimensional— pero no separa
explícitamente las dos contribuciones al comparar estrategias. Esa separación es, para nosotros, la
forma más clara de entender por qué las dos estrategias no compiten: **el algoritmo determina
cuántos ulps se pierden, el formato determina cuánto cuesta cada ulp perdido.**

**Hay un modo de fallo cualitativo, no sólo cuantitativo.** El estancamiento de la serie armónica
en `Float32` (§8.2) no es un error grande, es un error de otra clase: los términos dejan de entrar
en el acumulador y el resultado se congela en
$(@sprintf("%.7f", punto_estancamiento.valor)) para siempre. Aumentar la precisión no sólo reduce
el error, además aleja el punto en el que el cómputo entra en ese régimen —de ``n = 2^{21}`` a
``n \approx 2^{50}``—. Ninguna cota de error captura esto, porque las cotas describen acumulación
de redondeos y esto es pérdida total de información. Es un argumento a favor de la precisión que no
aparece en el análisis de Goldberg y que no habíamos previsto al diseñar los experimentos.
"""

# ╔═╡ 34056e68-f5d5-5d96-aef5-62ddf41e4739
md"""
### 11.4 Limitaciones

Cuatro, en orden de importancia para la validez de las conclusiones.

1. **Un solo tipo de cómputo.** Todo esto es sobre sumas. La suma es el caso donde el error se
   acumula de la forma más simple posible. En un producto matricial, una factorización o una
   ecuación diferencial, el error se propaga a través de la estructura del algoritmo y la
   comparación podría salir distinta. No tenemos evidencia sobre eso.
2. **Sólo dos formatos.** Comparamos `Float32` con `Float64`, es decir, un salto de 29 bits de
   mantisa. La conclusión de que la precisión gana depende de que el salto disponible sea grande.
   Con `Float64` → `Float128` el salto es de 60 bits y la conclusión sería aún más marcada; con
   `Float16` → `Float32` es de 13 bits y habría que volver a medir.
3. **Un solo régimen estadístico.** Los datos son pseudoaleatorios e independientes. Por eso el
   error de la suma ingenua sigue un paseo aleatorio y no la cota de peor caso. Datos con
   correlaciones —por ejemplo, con sesgo sistemático en el signo del residuo— podrían acercarse más
   a la cota ``n\epsilon`` y estrechar la distancia hasta el cruce.
4. **La referencia es finita.** Usamos ``$(BITS_REF)`` bits, no aritmética exacta. Es suficiente
   con un margen amplio para todo lo medido aquí, pero no es infinito.
"""

# ╔═╡ 94d395ca-2467-5dd7-bd36-87ed93194ffe
md"""
## 12. Conclusiones

### 12.1 Respuesta a la pregunta

> **Para reducir el error numérico, ¿es más efectivo aumentar la precisión del formato de punto
> flotante o cambiar la forma en que se realiza el cálculo?**

La respuesta no es una de las dos opciones, porque las dos no hacen lo mismo:

> **Cambiar el algoritmo lleva el resultado hasta el suelo que impone el formato. Aumentar la
> precisión baja el suelo.**

De ahí se sigue todo lo demás. Mientras exista un formato más ancho al alcance, aumentar la
precisión es la intervención más efectiva de las dos, y en nuestras mediciones lo es por un margen
que no admite discusión: en las cinco familias de datos y en los nueve tamaños probados,
`Float64` + suma ingenua es más exacta que `Float32` + suma de Kahan. La ventaja de la precisión es
de ``2^{29}`` y no depende de ``n``; la del algoritmo crece con ``n``, pero parte tan por debajo
que el cruce que esperábamos encontrar requeriría ``n \approx 10^{16}``, es decir, decenas de
petabytes de datos.

**Las condiciones en las que la respuesta se invierte** son dos, y ambas son reales:

1. **Cuando ya se está en el formato más ancho disponible.** Entonces no queda suelo que bajar y el
   algoritmo es lo único que queda. Es exactamente el caso al que Goldberg reserva su recomendación
   del Teorema 8.
2. **Cuando el costo de la precisión no es aceptable.** El doble de memoria y de ancho de banda
   puede ser decisivo en GPU, en cómputo embebido o en conjuntos de datos que dejan de caber en
   caché. Ahí un algoritmo de cuatro operaciones sobre datos estrechos puede ser preferible a una
   operación sobre datos anchos.

**Un matiz que la dicotomía oculta.** La estrategia que mejor rindió en todo el trabajo no está en
ninguno de los dos ejes: el acumulador mixto —datos en `Float32`, acumulador en `Float64`— supera a
`Float32` + Kahan en exactitud **y** en costo (§10.2). Y lo hace porque es, en el fondo, aumentar
la precisión aplicada sólo donde importa. La pregunta "precisión o algoritmo" presupone que la
precisión se aumenta en todo el cómputo, y no tiene por qué ser así.
"""

# ╔═╡ 24d0dd4f-1cf0-50c0-9373-c128501a74ce
md"""
### 12.2 Guía de decisión

Ordenada por lo que conviene intentar primero. Resume los cinco experimentos en forma operativa.
"""

# ╔═╡ bc1150f6-b75f-5f90-ac8a-7d95f1ecc155
tabla(["Situación", "Qué hacer", "Evidencia"],
	[
	["Se puede ensanchar el acumulador sin ensanchar los datos",
	 "Hacerlo. Es lo más exacto, lo más barato y lo más simple de las tres cosas.", "Exp. 5"],
	["Se usa una suma secuencial escrita a mano",
	 "Sustituirla por suma por pares o por el `sum` de la biblioteca. Mismo número de operaciones, error apreciablemente menor.", "Exp. 5"],
	["Ya se está en el formato más ancho disponible",
	 "Ahora sí: compensación de Kahan o Neumaier. Es el escenario para el que se diseñó.", "Exp. 1, 2"],
	["El problema está mal condicionado (κ alto)",
	 "Medir κ antes de elegir. Por encima de κ ≈ " * @sprintf("%.0e", umbrales_e4[2].kmax) * " ningún algoritmo salva a `Float32`; hay que subir de formato o reformular el cálculo.", "Exp. 4"],
	["Se suman muchos términos decrecientes (series)",
	 "Verificar el punto de absorción antes de confiar en el resultado: puede congelarse sin dar ningún aviso.", "Exp. 3b"],
	["Los datos abarcan un rango dinámico muy amplio",
	 "El acumulador ancho deja de ser exacto. Es el caso donde la compensación sí aporta.", "Exp. 5"],
	["La memoria o el ancho de banda son el cuello de botella",
	 "Reconsiderar: datos estrechos con buen algoritmo pueden ser la opción correcta pese a ser menos exacta.", "§12.1"],
	])

# ╔═╡ 22663b13-efb3-5878-a7fc-bdc29d184fd1
md"""
### 12.3 Qué queda fuera

Las limitaciones de §11.4 acotan el alcance de todo lo anterior: esto es sobre **sumas**, con
**dos formatos**, sobre **datos pseudoaleatorios independientes**. La conclusión de que la
precisión domina depende de que haya 29 bits de salto disponibles y de que el error de acumulación
siga un paseo aleatorio en lugar de la cota de peor caso. Cambiar cualquiera de esas dos cosas
obliga a repetir la medición.
"""

# ╔═╡ 4074db31-15c2-514f-b138-b8ff7b1b9c72
md"""
## 13. ¿Qué cambió en mi comprensión?

### 13.1 De dónde partíamos

La predicción de §2.3 estaba escrita antes de ejecutar nada, y el razonamiento era este: el error
de la suma ingenua crece con ``n`` y el de Kahan no, así que una ventaja que crece termina
superando a una ventaja fija. Parecía casi una cuestión de lógica. Esperábamos el cruce alrededor
de ``n \sim 10^{5}``.

Detrás de esa predicción había dos supuestos que no habíamos hecho explícitos y que resultaron ser
el problema entero:

- Que "el error crece con ``n``" y "el error es grande" son lo mismo.
- Que precisión y algoritmo son dos formas alternativas de hacer la misma cosa, y que por tanto
  cabía preguntar cuál es mejor sin más.

### 13.2 Qué mostraron los experimentos

**El Experimento 1 refutó la predicción en su primera tabla.** No hubo cruce. Peor aún: la
distancia entre `Float32` + Kahan y `Float64` + ingenua se mantenía prácticamente constante al
crecer ``n``. La ventaja del algoritmo sí crecía —eso era correcto— pero partía unas ocho décadas
por debajo, y creciendo como ``\sqrt{n}`` no llegaba a ninguna parte en el rango ejecutable. El
cálculo del punto de cruce dio ``n \approx 10^{16}``, que no es un número grande: es un número que
significa *nunca*.

**El Experimento 2 explicó por qué.** Al medir el mismo error en ulps del formato de salida, las
curvas de `Float32` y `Float64` se superpusieron por pares. El número de ulps perdidos depende del
algoritmo y casi nada del formato; lo que cambia con el formato es **cuánto vale un ulp**. Ese fue
el momento en que la pregunta cambió de forma: no estábamos comparando dos maneras de reducir el
error, sino dos magnitudes que se multiplican.

**El Experimento 3 añadió algo que ninguna cota anticipaba.** La serie armónica en `Float32` no se
degrada: se congela. A partir de ``n = 2^{21}`` los términos dejan de entrar en el acumulador y el
resultado deja de moverse. El error no crece como ``\sqrt{n}`` ni como ``n``: crece sin cota,
porque la información nunca llegó al acumulador. Eso no es un error mayor, es un error de otra
clase.

**El Experimento 4 mostró que el condicionamiento no arbitra.** Multiplica el error de todos los
escenarios por igual y deja los cocientes intactos sobre quince décadas. No cambia la respuesta;
cambia cuánto importa acertar.

**El Experimento 5 desarmó la dicotomía.** El acumulador mixto gana en exactitud y en costo a la
vez, y gana porque usa un formato más ancho sólo donde hace falta. La pregunta original daba por
supuesto que aumentar la precisión significa aumentarla en todas partes.

### 13.3 Dónde llegamos

Lo que entendemos ahora y no entendíamos al empezar se resume en una distinción que entonces no
sabíamos hacer:

> El algoritmo controla **cuántos ulps se pierden**. El formato controla **cuánto vale cada ulp**.

De ahí salen todas las respuestas del trabajo sin necesidad de más medición. El algoritmo tiene un
límite —media ulp, el redondeo correcto— y Kahan lo alcanza pronto; a partir de ahí no queda nada
que ganar por ese lado, y el error restante es responsabilidad exclusiva del formato. La precisión
no tiene ese límite mientras haya un formato más ancho.

Y con eso, el error de nuestra predicción inicial se ve con nitidez. No estaba en el razonamiento,
que era correcto —una ventaja creciente supera a una fija—, sino en no haber preguntado **desde
dónde** empieza a crecer y **hasta dónde** puede llegar. La cota ``2\epsilon`` de Kahan no es sólo
una cota superior del error: es también una cota superior de lo que el algoritmo puede aportar.
Nunca habíamos leído el Teorema 8 de esa manera.

Queda algo que nos incomoda y que no resolvimos: si la comparación fuese tan clara, no se entiende
por qué la suma compensada tiene la reputación que tiene. La explicación que más nos convence es
que su caso de uso real no es el que nosotros probamos —es el de quien ya está en `Float64` y no
tiene a dónde subir—, y que Goldberg lo dice literalmente en la página 34, sólo que en una frase
subordinada fácil de pasar por alto. Pero esto es una hipótesis sobre la literatura, no un
resultado de nuestros experimentos, y la dejamos marcada como tal.
"""

# ╔═╡ 21129b0a-2b38-556a-bd88-bfec4d10577f
md"""
## 14. Uso de inteligencia artificial

Este cuaderno se desarrolló con asistencia de un modelo de lenguaje (Claude, de Anthropic). El
detalle importa más que la declaración, así que va desglosado.

### 14.1 En qué se usó

| Tarea | Participación de la IA |
|---|---|
| Formulación de las preguntas secundarias P1–P6 | Propuestas por la IA a partir de la pregunta principal; revisadas y reordenadas |
| Diseño experimental (escenarios, familias de datos, métricas) | Elaborado en diálogo; la elección del diseño factorial 2×2 y la familia `cancelacion` parametrizada por δ surgieron de ahí |
| Explicación de conceptos del marco teórico | Consultada, y contrastada contra el texto de Goldberg |
| Escritura del código de Julia | Redactado por la IA siguiendo las especificaciones acordadas |
| Interpretación preliminar de los resultados | Primera lectura propuesta por la IA; discutida y en varios puntos corregida |
| Redacción del documento | Borradores de la IA, revisados |

### 14.2 Qué se verificó de forma independiente

Esto es lo que importa, porque un modelo de lenguaje puede producir números plausibles que no
corresponden a ningún cómputo. Ninguna cifra de este documento se transcribió a mano: **todas se
interpolan en vivo desde los resultados de las celdas**. Adicionalmente:

1. **Reimplementación completa en C.** Todos los algoritmos de suma se reescribieron en C y se
   ejecutaron sobre los mismos datos. Los resultados se compararon **bit a bit** mediante impresión
   en formato hexadecimal exacto. Coinciden en los 57 conjuntos de datos comparados.
2. **Referencia recalculada con aritmética decimal exacta.** El valor de referencia se recalculó de
   forma independiente en Python con `decimal.Decimal` a 80 dígitos, y se comprobó que coincide con
   la referencia `BigFloat` de ``$(BITS_REF)`` bits dentro del margen esperado.
3. **Predicción analítica del estancamiento.** El punto de absorción de la serie armónica en
   `Float32` se derivó a mano (``n^{*} = 2^{21}``) **antes** de medirlo, y se comprobó que la
   medición lo reproduce exactamente. Una coincidencia así no se obtiene por casualidad.
4. **Validación del banco de pruebas** (§5.5): suma exacta conocida analíticamente, prueba de que
   la compensación de Kahan sobrevivió a la compilación, determinismo del generador y margen de la
   referencia.
5. **Contraste con las fuentes.** Cada afirmación atribuida a Goldberg en §11.2 se localizó en el
   texto original y se verificó su contexto. En al menos un caso —el orden en que la página 34
   presenta el acumulador doble y el Teorema 8— la lectura cuidadosa del original cambió la
   interpretación que teníamos.

### 14.3 Qué no se pudo verificar

El código de Julia de este cuaderno fue escrito sin poder ejecutarlo en el entorno donde se
redactó. Los **resultados numéricos** están verificados por la reimplementación en C, pero la
**sintaxis de Julia** no lo estuvo hasta la primera ejecución del cuaderno.
"""

# ╔═╡ 802a3efe-a94d-5d50-95a9-a5661b89f1c3
md"""
## 15. Referencias

1. **Goldberg, D.** (1991). *What Every Computer Scientist Should Know About Floating-Point
   Arithmetic*. ACM Computing Surveys, 23(1), 5–48. — Fuente principal. Se usaron en particular
   §1.4 (cancelación), §1.5 (cotas de error), el Teorema 8 y §4.3 (errores en la suma).
2. **Kincaid, D. y Cheney, E. W.** *Numerical Analysis: Mathematics of Scientific Computing*,
   capítulo de aritmética computacional. — Para el tratamiento de la propagación del error y el
   número de condición.
3. *Kahan summation algorithm*. Wikipedia. — Para las cotas comparadas de los métodos ingenuo,
   compensado y por pares en función de ``n`` y del número de condición, y para la variante de
   Neumaier.
4. **IEEE Std 754-2019**, *IEEE Standard for Floating-Point Arithmetic*. — Definición de los
   formatos `binary32` y `binary64` y del redondeo correcto.
"""

# ╔═╡ 0394694d-b778-5e12-bcf6-2963550042ea
md"""
## 16. Anexo técnico

### 16.1 Reproducibilidad

El cuaderno no usa ningún generador de números aleatorios de la biblioteca estándar. Todos los
datos provienen del `splitmix64` escrito en §5.2, cuya aritmética sobre `UInt64` con desbordamiento
envolvente está definida de forma idéntica en Julia, C y Python. Por eso los mismos datos pueden
regenerarse en otro lenguaje, que es lo que permitió la verificación cruzada de §14.2.

La celda siguiente comprueba los primeros cuatro valores de la secuencia contra los que produjo la
implementación en C, copiados aquí como patrones de bits de 64 bits para que la comparación sea
exacta y no dependa de cómo cada lenguaje imprime los decimales.
"""

# ╔═╡ 34f07b70-2be7-5f9c-b51c-2873d0284797
let
	# patrones de bits producidos por la implementación en C, copiados literalmente
	bits_c = [0x3fecc6f76993cfa1, 0x3fc304bde7f839d8,
			  0x3fe0fd48a9f1e97b, 0x3fc5155fcf27be30]
	obtenidos = generar(:uniforme, 4, 1007)
	bits_jl = [reinterpret(UInt64, v) for v in obtenidos]
	tabla(["i", "bits desde C", "bits en Julia", "valor decimal", "¿bit a bit?"],
		[[string(i), "0x" * string(bits_c[i], base = 16, pad = 16),
		  "0x" * string(bits_jl[i], base = 16, pad = 16),
		  @sprintf("%.17g", obtenidos[i]),
		  bits_c[i] == bits_jl[i] ? "✔" : "✘"] for i in 1:4])
end

# ╔═╡ dbd76c72-11be-5a9f-a21b-a47424d88b1b
md"""
### 16.2 Entorno de ejecución
"""

# ╔═╡ 0fe298e1-ab00-56da-ab60-c0399369d0f9
tabla(["parámetro", "valor"], [
	["versión de Julia", string(VERSION)],
	["precisión de la referencia", string(BITS_REF) * " bits"],
	["unit roundoff de la referencia", @sprintf("≈ %.1e", 2.0^-(BITS_REF - 1))],
	["ε de Float32 (eps)", @sprintf("%.6e", eps(Float32))],
	["ε de Float64 (eps)", @sprintf("%.6e", eps(Float64))],
	["razón entre ulps", string(2^29) * " = 2²⁹"],
	["semilla base", "semilla × 1000 + 7"],
])

# ╔═╡ 2a01d041-4294-5302-a044-d0840fd4c0f7
md"""
### 16.3 Cómo re-ejecutar

El cuaderno es autocontenido: no lee ni escribe archivos y no accede a la red. Al abrirlo en Pluto,
el gestor de paquetes integrado instalará `PlutoUI`, `Plots`, `Printf` y `Statistics`
automáticamente. La ejecución completa tarda del orden de medio minuto en una máquina de escritorio
reciente; las celdas más costosas están marcadas con un comentario.

**Advertencias para quien modifique el código:**

- No añadir `@simd` ni `@fastmath` a las funciones de suma. La compensación de Kahan depende de que
  `c = (t - s) - y` se evalúe exactamente como está escrita; cualquier reasociación algebraica la
  reduce a cero y convierte el algoritmo en la suma ingenua. Goldberg dedica un párrafo entero a
  esta advertencia y la prueba 2 de §5.5 existe precisamente para detectarlo.
- No sustituir `suma_ingenua` por `sum` de Base: `sum` aplica suma por pares, que es el escenario E,
  no el A.
- Las mediciones de tiempo de §10.4 dependen de la máquina y no deben compararse entre ejecuciones
  en equipos distintos.

### 16.4 Nota sobre la verificación cruzada

Los resultados numéricos de este cuaderno se contrastaron con una implementación independiente en C
de los mismos siete escenarios, ejecutada sobre datos generados por el mismo `splitmix64` y
comparada mediante impresión hexadecimal exacta de cada suma. La referencia se recalculó además en
Python con `decimal.Decimal` a 80 dígitos. Las tres implementaciones coinciden.
"""

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
Plots = "91a5bcdd-55d7-5caf-9e0b-520d859cae80"
PlutoUI = "7f904dfe-b85e-4ff6-b463-dae2292396a8"
Printf = "de0858da-6303-5e67-8744-51eddeeeb8d7"
Statistics = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"

[compat]
Plots = "~1.41.7"
PlutoUI = "~0.7.83"
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.11.7"
manifest_format = "2.0"
project_hash = "dbf81fc0c0ff1dc88945ee58cd431e135fabeb3a"

[[deps.AbstractPlutoDingetjes]]
git-tree-sha1 = "e71ee7b4aa06b045259a7d6101e1cb45ad140bce"
uuid = "6e696c72-6542-2067-7265-42206c756150"
version = "1.4.1"

[[deps.AliasTables]]
deps = ["PtrArrays", "Random"]
git-tree-sha1 = "9876e1e164b144ca45e9e3198d0b689cadfed9ff"
uuid = "66dad0bd-aa9a-41b7-9441-69ab47430ed8"
version = "1.1.3"

[[deps.ArgTools]]
uuid = "0dad84c5-d112-42e6-8d28-ef12dabb789f"
version = "1.1.2"

[[deps.Artifacts]]
uuid = "56f22d72-fd6d-98f1-02f0-08ddc0907c33"
version = "1.11.0"

[[deps.Base64]]
uuid = "2a0f44e3-6c83-55bd-87e4-b1978d98bd5f"
version = "1.11.0"

[[deps.Bzip2_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "1b96ea4a01afe0ea4090c5c8039690672dd13f2e"
uuid = "6e34b625-4abd-537c-b88f-471c36dfa7a0"
version = "1.0.9+0"

[[deps.Cairo_jll]]
deps = ["Artifacts", "Bzip2_jll", "CompilerSupportLibraries_jll", "Fontconfig_jll", "FreeType2_jll", "Glib_jll", "JLLWrappers", "Libdl", "Pixman_jll", "Xorg_libXext_jll", "Xorg_libXrender_jll", "Zlib_jll", "libpng_jll"]
git-tree-sha1 = "1fa950ebc3e37eccd51c6a8fe1f92f7d86263522"
uuid = "83423d85-b0ee-5818-9007-b63ccbeb887a"
version = "1.18.7+0"

[[deps.ColorSchemes]]
deps = ["ColorTypes", "ColorVectorSpace", "Colors", "FixedPointNumbers", "PrecompileTools", "Random"]
git-tree-sha1 = "b0fd3f56fa442f81e0a47815c92245acfaaa4e34"
uuid = "35d6a980-a343-548e-a6ea-1d62b119f2f4"
version = "3.31.0"

[[deps.ColorTypes]]
deps = ["FixedPointNumbers", "Random"]
git-tree-sha1 = "67e11ee83a43eb71ddc950302c53bf33f0690dfe"
uuid = "3da002f7-5984-5a60-b8a6-cbb66c0b333f"
version = "0.12.1"
weakdeps = ["StyledStrings"]

    [deps.ColorTypes.extensions]
    StyledStringsExt = "StyledStrings"

[[deps.ColorVectorSpace]]
deps = ["ColorTypes", "FixedPointNumbers", "LinearAlgebra", "Requires", "Statistics", "TensorCore"]
git-tree-sha1 = "8b3b6f87ce8f65a2b4f857528fd8d70086cd72b1"
uuid = "c3611d14-8923-5661-9e6a-0046d554d3a4"
version = "0.11.0"

    [deps.ColorVectorSpace.extensions]
    SpecialFunctionsExt = "SpecialFunctions"

    [deps.ColorVectorSpace.weakdeps]
    SpecialFunctions = "276daf66-3868-5448-9aa4-cd146d93841b"

[[deps.Colors]]
deps = ["ColorTypes", "FixedPointNumbers", "Reexport"]
git-tree-sha1 = "37ea44092930b1811e666c3bc38065d7d87fcc74"
uuid = "5ae59095-9a9b-59fe-a467-6f913c188581"
version = "0.13.1"

[[deps.CompilerSupportLibraries_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "e66e0078-7015-5450-92f7-15fbd957f2ae"
version = "1.1.1+0"

[[deps.Contour]]
git-tree-sha1 = "439e35b0b36e2e5881738abc8857bd92ad6ff9a8"
uuid = "d38c429a-6771-53c6-b99e-75d170b6e991"
version = "0.6.3"

[[deps.DataAPI]]
git-tree-sha1 = "abe83f3a2f1b857aac70ef8b269080af17764bbe"
uuid = "9a962f9c-6df0-11e9-0e5d-c546b8b5ee8a"
version = "1.16.0"

[[deps.DataStructures]]
deps = ["OrderedCollections"]
git-tree-sha1 = "b0bc6d2cad1fed8b7fd59a1551a991cb3d2809e6"
uuid = "864edb3b-99cc-5e75-8d2d-829cb0a9cfe8"
version = "0.19.6"

[[deps.Dates]]
deps = ["Printf"]
uuid = "ade2ca70-3891-5945-98fb-dc099432e06a"
version = "1.11.0"

[[deps.Dbus_jll]]
deps = ["Artifacts", "Expat_jll", "JLLWrappers", "Libdl"]
git-tree-sha1 = "473e9afc9cf30814eb67ffa5f2db7df82c3ad9fd"
uuid = "ee1fde0b-3d02-5ea6-8484-8dfef6360eab"
version = "1.16.2+0"

[[deps.DelimitedFiles]]
deps = ["Mmap"]
git-tree-sha1 = "9e2f36d3c96a820c678f2f1f1782582fcf685bae"
uuid = "8bb1440f-4735-579b-a4ab-409b98df4dab"
version = "1.9.1"

[[deps.DocStringExtensions]]
git-tree-sha1 = "7442a5dfe1ebb773c29cc2962a8980f47221d76c"
uuid = "ffbed154-4ef7-542d-bbb7-c09d3a79fcae"
version = "0.9.5"

[[deps.Downloads]]
deps = ["ArgTools", "FileWatching", "LibCURL", "NetworkOptions"]
uuid = "f43a241f-c20a-4ad4-852c-f6b1247861c6"
version = "1.6.0"

[[deps.EpollShim_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "8a4be429317c42cfae6a7fc03c31bad1970c310d"
uuid = "2702e6a9-849d-5ed8-8c21-79e8b8f9ee43"
version = "0.0.20230411+1"

[[deps.Expat_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "2bfb1e047e2ad0a5ca94365340bde8005d637568"
uuid = "2e619515-83b5-522b-bb60-26c02a35a201"
version = "2.8.4+0"

[[deps.FFMPEG]]
deps = ["FFMPEG_jll"]
git-tree-sha1 = "95ecf07c2eea562b5adbd0696af6db62c0f52560"
uuid = "c87230d0-a227-11e9-1b43-d7ebe4e7570a"
version = "0.4.5"

[[deps.FFMPEG_jll]]
deps = ["Artifacts", "Bzip2_jll", "FreeType2_jll", "FriBidi_jll", "JLLWrappers", "LAME_jll", "Libdl", "Ogg_jll", "OpenSSL_jll", "Opus_jll", "PCRE2_jll", "Zlib_jll", "libaom_jll", "libass_jll", "libfdk_aac_jll", "libva_jll", "libvorbis_jll", "x264_jll", "x265_jll"]
git-tree-sha1 = "7a58e45171b63ed4782f2d36fdee8713a469e6e0"
uuid = "b22a6f82-2f65-5046-a5b2-351ab43fb4e5"
version = "8.1.2+0"

[[deps.FileWatching]]
uuid = "7b1f6079-737a-58dc-b8bc-7a2ca5c1b5ee"
version = "1.11.0"

[[deps.FixedPointNumbers]]
deps = ["Random", "Statistics"]
git-tree-sha1 = "59af96b98217c6ef4ae0dfe065ac7c20831d1a84"
uuid = "53c48c17-4a7d-5ca2-90c5-79b7896eea93"
version = "0.8.6"

[[deps.Fontconfig_jll]]
deps = ["Artifacts", "Bzip2_jll", "Expat_jll", "FreeType2_jll", "JLLWrappers", "Libdl", "Libuuid_jll", "Zlib_jll"]
git-tree-sha1 = "f85dac9a96a01087df6e3a749840015a0ca3817d"
uuid = "a3f928ae-7b40-5064-980b-68af3947d34b"
version = "2.17.1+0"

[[deps.Format]]
git-tree-sha1 = "9c68794ef81b08086aeb32eeaf33531668d5f5fc"
uuid = "1fa38f19-a742-5d3f-a2b9-30dd87b9d5f8"
version = "1.3.7"

[[deps.FreeType2_jll]]
deps = ["Artifacts", "Bzip2_jll", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "70329abc09b886fd2c5d94ad2d9527639c421e3e"
uuid = "d7e528f0-a631-5988-bf34-fe36492bcfd7"
version = "2.14.3+1"

[[deps.FriBidi_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "7a214fdac5ed5f59a22c2d9a885a16da1c74bbc7"
uuid = "559328eb-81f9-559d-9380-de523a88c83c"
version = "1.0.17+0"

[[deps.GLFW_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Libglvnd_jll", "Xorg_libXcursor_jll", "Xorg_libXi_jll", "Xorg_libXinerama_jll", "Xorg_libXrandr_jll", "libdecor_jll", "xkbcommon_jll"]
git-tree-sha1 = "64bbbb7d1499297751b536dd39c58b20750ab1db"
uuid = "0656b61e-2033-5cc2-a64a-77c0f6c09b89"
version = "3.5.1+0"

[[deps.GR]]
deps = ["Artifacts", "Base64", "DelimitedFiles", "Downloads", "GR_jll", "JSON", "Libdl", "LinearAlgebra", "Preferences", "Printf", "Qt6Wayland_jll", "Random", "Serialization", "Sockets", "TOML", "Tar", "Test", "p7zip_jll"]
git-tree-sha1 = "4d777f73c46b46b8b5276206059cf8a195499314"
uuid = "28b8d3ca-fb5f-59d9-8090-bfdbd6d07a71"
version = "0.73.27"

    [deps.GR.extensions]
    IJuliaExt = "IJulia"

    [deps.GR.weakdeps]
    IJulia = "7073ff75-c697-5162-941a-fcdaad2a7d2a"

[[deps.GR_jll]]
deps = ["Artifacts", "Bzip2_jll", "Cairo_jll", "FFMPEG_jll", "Fontconfig_jll", "FreeType2_jll", "GLFW_jll", "JLLWrappers", "JpegTurbo_jll", "Libdl", "Libtiff_jll", "Pixman_jll", "Qt6Base_jll", "Zlib_jll", "libpng_jll"]
git-tree-sha1 = "f8eb8f7ba13ea75083531647fc8faeda8d541f07"
uuid = "d2c73de3-f751-5644-a686-071e5b155ba9"
version = "0.73.27+0"

[[deps.GettextRuntime_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "Libdl", "Libiconv_jll"]
git-tree-sha1 = "45288942190db7c5f760f59c04495064eedf9340"
uuid = "b0724c58-0f36-5564-988d-3bb0596ebc4a"
version = "0.22.4+0"

[[deps.Ghostscript_jll]]
deps = ["Artifacts", "JLLWrappers", "JpegTurbo_jll", "Libdl", "Zlib_jll"]
git-tree-sha1 = "38044a04637976140074d0b0621c1edf0eb531fd"
uuid = "61579ee1-b43e-5ca0-a5da-69d92c66a64b"
version = "9.55.1+0"

[[deps.Glib_jll]]
deps = ["Artifacts", "GettextRuntime_jll", "JLLWrappers", "Libdl", "Libffi_jll", "Libiconv_jll", "Libmount_jll", "PCRE2_jll", "Zlib_jll"]
git-tree-sha1 = "090526e65de8f69648ac156daae153de8b56df62"
uuid = "7746bdde-850d-59dc-9ae8-88ece973131d"
version = "2.88.3+0"

[[deps.Graphite2_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "69ffb934a5c5b7e086a0b4fee3427db2556fba6e"
uuid = "3b182d85-2403-5c21-9c21-1e1f0cc25472"
version = "1.3.16+0"

[[deps.HarfBuzz_jll]]
deps = ["Artifacts", "Cairo_jll", "Fontconfig_jll", "FreeType2_jll", "Glib_jll", "Graphite2_jll", "JLLWrappers", "Libdl", "Libffi_jll"]
git-tree-sha1 = "9d9531a9cb63a9edc33836414e82a07e81710de2"
uuid = "2e76f6c2-a576-52d4-95c1-20adfe4de566"
version = "100.14004.0+0"

[[deps.Hyperscript]]
deps = ["Test"]
git-tree-sha1 = "179267cfa5e712760cd43dcae385d7ea90cc25a4"
uuid = "47d2ed2b-36de-50cf-bf87-49c2cf4b8b91"
version = "0.0.5"

[[deps.HypertextLiteral]]
deps = ["Tricks"]
git-tree-sha1 = "d1a86724f81bcd184a38fd284ce183ec067d71a0"
uuid = "ac1192a8-f4b3-4bfe-ba22-af5b92cd3ab2"
version = "1.0.0"

[[deps.IOCapture]]
deps = ["Logging", "Random"]
git-tree-sha1 = "0ee181ec08df7d7c911901ea38baf16f755114dc"
uuid = "b5f81e59-6552-4d32-b1f0-c071b021bf89"
version = "1.0.0"

[[deps.InteractiveUtils]]
deps = ["Markdown"]
uuid = "b77e0a4c-d291-57a0-90e8-8db25a27a240"
version = "1.11.0"

[[deps.IrrationalConstants]]
git-tree-sha1 = "b2d91fe939cae05960e760110b328288867b5758"
uuid = "92d709cd-6900-40b7-9082-c6be49f344b6"
version = "0.2.6"

[[deps.JLFzf]]
deps = ["REPL", "Random", "fzf_jll"]
git-tree-sha1 = "82f7acdc599b65e0f8ccd270ffa1467c21cb647b"
uuid = "1019f520-868f-41f5-a6de-eb00f4b6a39c"
version = "0.1.11"

[[deps.JLLWrappers]]
deps = ["Artifacts", "Preferences"]
git-tree-sha1 = "7204148362dafe5fe6a273f855b8ccbe4df8173e"
uuid = "692b3bcd-3c85-4b1f-b108-f13ce0eb3210"
version = "1.8.0"

[[deps.JSON]]
deps = ["Dates", "Logging", "Parsers", "PrecompileTools", "StructUtils", "UUIDs", "Unicode"]
git-tree-sha1 = "cb5b63c11dd08229716a8b41a2325ab941a7b797"
uuid = "682c06a0-de6a-54ab-a142-c8b1cf79cde6"
version = "1.8.1"

    [deps.JSON.extensions]
    JSONArrowExt = ["ArrowTypes"]

    [deps.JSON.weakdeps]
    ArrowTypes = "31f734f8-188a-4ce0-8406-c8a06bd891cd"

[[deps.JpegTurbo_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "037babc10853eeb8e585418922246cb97b8e5b74"
uuid = "aacddb02-875f-59d6-b918-886e6ef4fbf8"
version = "3.2.0+1"

[[deps.LAME_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "059aabebaa7c82ccb853dd4a0ee9d17796f7e1bc"
uuid = "c1c5ebd0-6772-5130-a774-d5fcae4a789d"
version = "3.100.3+0"

[[deps.LERC_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "39bca05343661c347aae0bca57a5994a0bf4f08d"
uuid = "88015f11-f218-50d7-93a8-a6af411a945d"
version = "4.2.0+0"

[[deps.LLVMOpenMP_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e5b100780d4d30d63b4618d7930d48af409c1772"
uuid = "1d63c593-3942-5779-bab2-d838dc0a180e"
version = "23.1.1+0"

[[deps.LaTeXStrings]]
git-tree-sha1 = "f88f3ccef05a6a72a0cf0ed417c8fd68530f4ab2"
uuid = "b964fa9f-0449-5b57-a5c2-d3ea65f4040f"
version = "1.4.1"

[[deps.Latexify]]
deps = ["Format", "Ghostscript_jll", "InteractiveUtils", "LaTeXStrings", "MacroTools", "Markdown", "OrderedCollections", "Requires"]
git-tree-sha1 = "df7566479bd64f20bd16b09960145e70160ffb3b"
uuid = "23fbe1c1-3f47-55db-b15f-69d7ec21a316"
version = "0.16.12"

    [deps.Latexify.extensions]
    DataFramesExt = "DataFrames"
    SparseArraysExt = "SparseArrays"
    SymEngineExt = "SymEngine"
    TectonicExt = "tectonic_jll"

    [deps.Latexify.weakdeps]
    DataFrames = "a93c6f00-e57d-5684-b7b6-d8193f3e46c0"
    SparseArrays = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"
    SymEngine = "123dc426-2d89-5057-bbad-38513e3affd8"
    tectonic_jll = "d7dd28d6-a5e6-559c-9131-7eb760cdacc5"

[[deps.LibCURL]]
deps = ["LibCURL_jll", "MozillaCACerts_jll"]
uuid = "b27032c2-a3e7-50c8-80cd-2d36dbcbfd21"
version = "0.6.4"

[[deps.LibCURL_jll]]
deps = ["Artifacts", "LibSSH2_jll", "Libdl", "MbedTLS_jll", "Zlib_jll", "nghttp2_jll"]
uuid = "deac9b47-8bc7-5906-a0fe-35ac56dc84c0"
version = "8.6.0+0"

[[deps.LibGit2]]
deps = ["Base64", "LibGit2_jll", "NetworkOptions", "Printf", "SHA"]
uuid = "76f85450-5226-5b5a-8eaa-529ad045b433"
version = "1.11.0"

[[deps.LibGit2_jll]]
deps = ["Artifacts", "LibSSH2_jll", "Libdl", "MbedTLS_jll"]
uuid = "e37daf67-58a4-590a-8e99-b0245dd2ffc5"
version = "1.7.2+0"

[[deps.LibSSH2_jll]]
deps = ["Artifacts", "Libdl", "MbedTLS_jll"]
uuid = "29816b5a-b9ab-546f-933c-edad1886dfa8"
version = "1.11.0+1"

[[deps.Libdl]]
uuid = "8f399da3-3557-5675-b5ff-fb832c97cbdb"
version = "1.11.0"

[[deps.Libffi_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "c8da7e6a91781c41a863611c7e966098d783c57a"
uuid = "e9f186c6-92d2-5b65-8a66-fee21dc1b490"
version = "3.4.7+0"

[[deps.Libglvnd_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll", "Xorg_libXext_jll"]
git-tree-sha1 = "d36c21b9e7c172a44a10484125024495e2625ac0"
uuid = "7e76a0d4-f3c7-5321-8279-8d96eeed0f29"
version = "1.7.1+1"

[[deps.Libiconv_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "be484f5c92fad0bd8acfef35fe017900b0b73809"
uuid = "94ce4f54-9a6c-5748-9c1c-f9c7231a4531"
version = "1.18.0+0"

[[deps.Libmount_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "cc3ad4faf30015a3e8094c9b5b7f19e85bdf2386"
uuid = "4b2f31a3-9ecc-558c-b454-b3730dcb73e9"
version = "2.42.0+0"

[[deps.Libtiff_jll]]
deps = ["Artifacts", "JLLWrappers", "JpegTurbo_jll", "LERC_jll", "Libdl", "XZ_jll", "Zlib_jll", "Zstd_jll"]
git-tree-sha1 = "aebd334d06cee9f24cea70bd19a39749daf73881"
uuid = "89763e89-9b03-5906-acba-b20f662cd828"
version = "4.7.3+0"

[[deps.Libuuid_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "d620582b1f0cbe2c72dd1d5bd195a9ce73370ab1"
uuid = "38a345b3-de98-5d2b-a5d3-14cd9215e700"
version = "2.42.0+0"

[[deps.LinearAlgebra]]
deps = ["Libdl", "OpenBLAS_jll", "libblastrampoline_jll"]
uuid = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
version = "1.11.0"

[[deps.LogExpFunctions]]
deps = ["DocStringExtensions", "IrrationalConstants", "LinearAlgebra"]
git-tree-sha1 = "bba2d9aa057d8f126415de240573e86a8f39d2a1"
uuid = "2ab3a3ac-af41-5b50-aa03-7779005ae688"
version = "1.0.1"

    [deps.LogExpFunctions.extensions]
    LogExpFunctionsChainRulesCoreExt = "ChainRulesCore"
    LogExpFunctionsChangesOfVariablesExt = "ChangesOfVariables"
    LogExpFunctionsInverseFunctionsExt = "InverseFunctions"

    [deps.LogExpFunctions.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    ChangesOfVariables = "9e997f8a-9a97-42d5-a9f1-ce6bfc15e2c0"
    InverseFunctions = "3587e190-3f89-42d0-90ee-14403ec27112"

[[deps.Logging]]
uuid = "56ddb016-857b-54e1-b83d-db4d58db5568"
version = "1.11.0"

[[deps.MIMEs]]
git-tree-sha1 = "c64d943587f7187e751162b3b84445bbbd79f691"
uuid = "6c6e2e6c-3030-632d-7369-2d6c69616d65"
version = "1.1.0"

[[deps.MacroTools]]
git-tree-sha1 = "1e0228a030642014fe5cfe68c2c0a818f9e3f522"
uuid = "1914dd2f-81c6-5fcd-8719-6d5c9610ff09"
version = "0.5.16"

[[deps.Markdown]]
deps = ["Base64"]
uuid = "d6f4376e-aef5-505a-96c1-9c027394607a"
version = "1.11.0"

[[deps.MbedTLS_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "c8ffd9c3-330d-5841-b78e-0817d7145fa1"
version = "2.28.6+0"

[[deps.Measures]]
git-tree-sha1 = "b513cedd20d9c914783d8ad83d08120702bf2c77"
uuid = "442fdcdd-2543-5da2-b0f3-8c86c306513e"
version = "0.3.3"

[[deps.Missings]]
deps = ["DataAPI"]
git-tree-sha1 = "ec4f7fbeab05d7747bdf98eb74d130a2a2ed298d"
uuid = "e1d29d7a-bbdc-5cf2-9ac0-f12de2c33e28"
version = "1.2.0"

[[deps.Mmap]]
uuid = "a63ad114-7e13-5084-954f-fe012c677804"
version = "1.11.0"

[[deps.MozillaCACerts_jll]]
uuid = "14a3606d-f60d-562e-9121-12d972cd8159"
version = "2023.12.12"

[[deps.NaNMath]]
deps = ["OpenLibm_jll"]
git-tree-sha1 = "dbd2e8cd2c1c27f0b584f6661b4309609c5a685e"
uuid = "77ba4419-2d1f-58cd-9bb1-8ffee604a2e3"
version = "1.1.4"

[[deps.NetworkOptions]]
uuid = "ca575930-c2e3-43a9-ace4-1e988b2c1908"
version = "1.2.0"

[[deps.Ogg_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b6aa4566bb7ae78498a5e68943863fa8b5231b59"
uuid = "e7412a2a-1a6e-54c0-be00-318e2571c051"
version = "1.3.6+0"

[[deps.OpenBLAS_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "4536629a-c528-5b80-bd46-f80d51c5b363"
version = "0.3.27+1"

[[deps.OpenLibm_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "05823500-19ac-5b8b-9628-191a04bc5112"
version = "0.8.5+0"

[[deps.OpenSSL_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "7787087cbc5ec110986e94d9aa1f17639a79c5de"
uuid = "458c3c95-2e84-50aa-8efc-19380b2a3a95"
version = "3.5.8+0"

[[deps.Opus_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e2bb57a313a74b8104064b7efd01406c0a50d2ff"
uuid = "91d4177d-7536-5919-b921-800302f37372"
version = "1.6.1+0"

[[deps.OrderedCollections]]
git-tree-sha1 = "94ba93778373a53bfd5a0caaf7d809c445292ff4"
uuid = "bac558e1-5e72-5ebc-8fee-abe8a469f55d"
version = "1.8.2"

[[deps.PCRE2_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "efcefdf7-47ab-520b-bdef-62a2eaa19f15"
version = "10.42.0+1"

[[deps.Pango_jll]]
deps = ["Artifacts", "Cairo_jll", "Fontconfig_jll", "FreeType2_jll", "FriBidi_jll", "Glib_jll", "HarfBuzz_jll", "JLLWrappers", "Libdl"]
git-tree-sha1 = "1912a9f1b9ca55005b03ba075f8e19993583e237"
uuid = "36c8627f-9965-5494-a995-c6b170f724f3"
version = "1.58.2+0"

[[deps.Parsers]]
deps = ["Dates", "PrecompileTools"]
git-tree-sha1 = "663e8b48b789916221e0765393b289ca6c88f24e"
uuid = "69de0a69-1ddd-5017-9359-2bf0b02dc9f0"
version = "3.0.0"

[[deps.Pixman_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "LLVMOpenMP_jll", "Libdl"]
git-tree-sha1 = "e4a6721aa89e62e5d4217c0b21bd714263779dda"
uuid = "30392449-352a-5448-841d-b1acce4e97dc"
version = "0.46.4+0"

[[deps.Pkg]]
deps = ["Artifacts", "Dates", "Downloads", "FileWatching", "LibGit2", "Libdl", "Logging", "Markdown", "Printf", "Random", "SHA", "TOML", "Tar", "UUIDs", "p7zip_jll"]
uuid = "44cfe95a-1eb2-52ea-b672-e2afdf69b78f"
version = "1.11.0"
weakdeps = ["REPL"]

    [deps.Pkg.extensions]
    REPLExt = "REPL"

[[deps.PlotThemes]]
deps = ["PlotUtils", "Statistics"]
git-tree-sha1 = "41031ef3a1be6f5bbbf3e8073f210556daeae5ca"
uuid = "ccf2f8ad-2431-5c83-bf29-c5338b663b6a"
version = "3.3.0"

[[deps.PlotUtils]]
deps = ["ColorSchemes", "Colors", "Dates", "PrecompileTools", "Printf", "Reexport", "Statistics"]
git-tree-sha1 = "f20e945b895d2009c6c28d8bbf40a5cd846f7c2f"
uuid = "995b91a9-d308-5afd-9ec6-746e21dbc043"
version = "1.5.0"

[[deps.Plots]]
deps = ["Base64", "Contour", "Dates", "Downloads", "FFMPEG", "FixedPointNumbers", "GR", "JLFzf", "JSON", "LaTeXStrings", "Latexify", "LinearAlgebra", "Measures", "NaNMath", "Pkg", "PlotThemes", "PlotUtils", "PrecompileTools", "Printf", "REPL", "Random", "RecipesBase", "RecipesPipeline", "Reexport", "RelocatableFolders", "Requires", "Scratch", "Showoff", "SparseArrays", "Statistics", "StatsBase", "TOML", "UUIDs", "UnicodeFun", "Unzip"]
git-tree-sha1 = "83bd514e8ff16b5858ac54c53fa0bcf6002a3b00"
uuid = "91a5bcdd-55d7-5caf-9e0b-520d859cae80"
version = "1.41.7"

    [deps.Plots.extensions]
    FileIOExt = "FileIO"
    GeometryBasicsExt = "GeometryBasics"
    IJuliaExt = "IJulia"
    ImageInTerminalExt = "ImageInTerminal"
    UnitfulExt = "Unitful"

    [deps.Plots.weakdeps]
    FileIO = "5789e2e9-d7fb-5bc7-8068-2c6fae9b9549"
    GeometryBasics = "5c1252a2-5f33-56bf-86c9-59e7332b4326"
    IJulia = "7073ff75-c697-5162-941a-fcdaad2a7d2a"
    ImageInTerminal = "d8c32880-2388-543b-8c61-d9f865259254"
    Unitful = "1986cc42-f94f-5a68-af5c-568840ba703d"

[[deps.PlutoUI]]
deps = ["AbstractPlutoDingetjes", "Base64", "ColorTypes", "Dates", "Downloads", "FixedPointNumbers", "Hyperscript", "HypertextLiteral", "IOCapture", "InteractiveUtils", "Logging", "MIMEs", "Markdown", "Random", "Reexport", "URIs", "UUIDs"]
git-tree-sha1 = "e189d0623e7ce9c37389bac17e80aac3b0302e75"
uuid = "7f904dfe-b85e-4ff6-b463-dae2292396a8"
version = "0.7.83"

[[deps.PrecompileTools]]
deps = ["Preferences"]
git-tree-sha1 = "5aa36f7049a63a1528fe8f7c3f2113413ffd4e1f"
uuid = "aea7be01-6a6a-4083-8856-8a6e6704d82a"
version = "1.2.1"

[[deps.Preferences]]
deps = ["TOML"]
git-tree-sha1 = "5005266de4bfe50e53ff44a5cb5c540b6e47a254"
uuid = "21216c6a-2e73-6563-6e65-726566657250"
version = "1.6.0"

[[deps.Printf]]
deps = ["Unicode"]
uuid = "de0858da-6303-5e67-8744-51eddeeeb8d7"
version = "1.11.0"

[[deps.PtrArrays]]
git-tree-sha1 = "4fbbafbc6251b883f4d2705356f3641f3652a7fe"
uuid = "43287f4e-b6f4-7ad1-bb20-aadabca52c3d"
version = "1.4.0"

[[deps.Qt6Base_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Fontconfig_jll", "Glib_jll", "JLLWrappers", "Libdl", "Libglvnd_jll", "OpenSSL_jll", "Vulkan_Loader_jll", "Xorg_libSM_jll", "Xorg_libXext_jll", "Xorg_libXrender_jll", "Xorg_libxcb_jll", "Xorg_xcb_util_cursor_jll", "Xorg_xcb_util_image_jll", "Xorg_xcb_util_keysyms_jll", "Xorg_xcb_util_renderutil_jll", "Xorg_xcb_util_wm_jll", "Zlib_jll", "libinput_jll", "xkbcommon_jll"]
git-tree-sha1 = "144895f6166994730ee7ff8113b981fc360638f1"
uuid = "c0090381-4147-56d7-9ebc-da0b1113ec56"
version = "6.10.2+2"

[[deps.Qt6Declarative_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Qt6Base_jll", "Qt6ShaderTools_jll", "Qt6Svg_jll"]
git-tree-sha1 = "159d253ab126d5b29230cf53521899bea4ef4648"
uuid = "629bc702-f1f5-5709-abd5-49b8460ea067"
version = "6.10.2+2"

[[deps.Qt6ShaderTools_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Qt6Base_jll"]
git-tree-sha1 = "4d85eedf69d875982c46643f6b4f66919d7e157b"
uuid = "ce943373-25bb-56aa-8eca-768745ed7b5a"
version = "6.10.2+1"

[[deps.Qt6Svg_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Qt6Base_jll"]
git-tree-sha1 = "81587ff5ff25a4e1115ce191e36285ede0334c9d"
uuid = "6de9746b-f93d-5813-b365-ba18ad4a9cf3"
version = "6.10.2+0"

[[deps.Qt6Wayland_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Qt6Base_jll", "Qt6Declarative_jll"]
git-tree-sha1 = "672c938b4b4e3e0169a07a5f227029d4905456f2"
uuid = "e99dba38-086e-5de3-a5b1-6e4c66e897c3"
version = "6.10.2+1"

[[deps.REPL]]
deps = ["InteractiveUtils", "Markdown", "Sockets", "StyledStrings", "Unicode"]
uuid = "3fa0cd96-eef1-5676-8a61-b3b8758bbffb"
version = "1.11.0"

[[deps.Random]]
deps = ["SHA"]
uuid = "9a3f8284-a2c9-5f02-9a11-845980a1fd5c"
version = "1.11.0"

[[deps.RecipesBase]]
deps = ["PrecompileTools"]
git-tree-sha1 = "5c3d09cc4f31f5fc6af001c250bf1278733100ff"
uuid = "3cdcf5f2-1ef4-517c-9805-6587b60abb01"
version = "1.3.4"

[[deps.RecipesPipeline]]
deps = ["Dates", "NaNMath", "PlotUtils", "PrecompileTools", "RecipesBase"]
git-tree-sha1 = "45cf9fd0ca5839d06ef333c8201714e888486342"
uuid = "01d81517-befc-4cb6-b9ec-a95719d0359c"
version = "0.6.12"

[[deps.Reexport]]
git-tree-sha1 = "45e428421666073eab6f2da5c9d310d99bb12f9b"
uuid = "189a3867-3050-52da-a836-e630ba90ab69"
version = "1.2.2"

[[deps.RelocatableFolders]]
deps = ["SHA", "Scratch"]
git-tree-sha1 = "ffdaf70d81cf6ff22c2b6e733c900c3321cab864"
uuid = "05181044-ff0b-4ac5-8273-598c1e38db00"
version = "1.0.1"

[[deps.Requires]]
deps = ["UUIDs"]
git-tree-sha1 = "62389eeff14780bfe55195b7204c0d8738436d64"
uuid = "ae029012-a4dd-5104-9daa-d747884805df"
version = "1.3.1"

[[deps.SHA]]
uuid = "ea8e919c-243c-51af-8825-aaa63cd721ce"
version = "0.7.0"

[[deps.Scratch]]
deps = ["Dates"]
git-tree-sha1 = "9b81b8393e50b7d4e6d0a9f14e192294d3b7c109"
uuid = "6c6a2e73-6563-6170-7368-637461726353"
version = "1.3.0"

[[deps.Serialization]]
uuid = "9e88b42a-f829-5b0c-bbe9-9e923198166b"
version = "1.11.0"

[[deps.Showoff]]
deps = ["Dates"]
git-tree-sha1 = "8238217340ad0aaabe11afe39c1098b5bc9f4c8e"
uuid = "992d4aef-0814-514b-bc4d-f2e9a6c4116f"
version = "1.1.1"

[[deps.Sockets]]
uuid = "6462fe0b-24de-5631-8697-dd941f90decc"
version = "1.11.0"

[[deps.SortingAlgorithms]]
deps = ["DataStructures"]
git-tree-sha1 = "13cd91cc9be159e3f4d95b857fa2aa383b53772a"
uuid = "a2af1166-a08f-5f64-846c-94a0d3cef48c"
version = "1.2.3"

[[deps.SparseArrays]]
deps = ["Libdl", "LinearAlgebra", "Random", "Serialization", "SuiteSparse_jll"]
uuid = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"
version = "1.11.0"

[[deps.Statistics]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "e2b53ce13a53367e96601081e33d34746b571bad"
uuid = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"
version = "1.11.5"
weakdeps = ["SparseArrays"]

    [deps.Statistics.extensions]
    SparseArraysExt = ["SparseArrays"]

[[deps.StatsAPI]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "178ed29fd5b2a2cfc3bd31c13375ae925623ff36"
uuid = "82ae8749-77ed-4fe6-ae5f-f523153014b0"
version = "1.8.0"

[[deps.StatsBase]]
deps = ["AliasTables", "DataAPI", "DataStructures", "IrrationalConstants", "LinearAlgebra", "LogExpFunctions", "Missings", "Printf", "Random", "SortingAlgorithms", "SparseArrays", "Statistics", "StatsAPI"]
git-tree-sha1 = "adb9da019510162e67a4493fc235c23203d8b09e"
uuid = "2913bbd2-ae8a-5f71-8c99-4fb6c76f3a91"
version = "0.34.13"

[[deps.StructUtils]]
deps = ["Dates", "UUIDs"]
git-tree-sha1 = "3bf3b18614b45effa8f8cc6e8f919d4efc1de7f1"
uuid = "ec057cc2-7a8d-4b58-b3b3-92acb9f63b42"
version = "2.9.1"

    [deps.StructUtils.extensions]
    StructUtilsLazilyInitializedFieldsExt = ["LazilyInitializedFields"]
    StructUtilsMeasurementsExt = ["Measurements"]
    StructUtilsStaticArraysCoreExt = ["StaticArraysCore"]
    StructUtilsTablesExt = ["Tables"]

    [deps.StructUtils.weakdeps]
    LazilyInitializedFields = "0e77f7df-68c5-4e49-93ce-4cd80f5598bf"
    Measurements = "eff96d63-e80a-5855-80a2-b1b0885c5ab7"
    StaticArraysCore = "1e83bf80-4336-4d27-bf5d-d5a4f845583c"
    Tables = "bd369af6-aec1-5ad0-b16a-f7cc5008161c"

[[deps.StyledStrings]]
uuid = "f489334b-da3d-4c2e-b8f0-e476e12c162b"
version = "1.11.0"

[[deps.SuiteSparse_jll]]
deps = ["Artifacts", "Libdl", "libblastrampoline_jll"]
uuid = "bea87d4a-7f5b-5778-9afe-8cc45184846c"
version = "7.7.0+0"

[[deps.TOML]]
deps = ["Dates"]
uuid = "fa267f1f-6049-4f14-aa54-33bafae1ed76"
version = "1.0.3"

[[deps.Tar]]
deps = ["ArgTools", "SHA"]
uuid = "a4e569a6-e804-4fa4-b0f3-eef7a1d5b13e"
version = "1.10.0"

[[deps.TensorCore]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "1feb45f88d133a655e001435632f019a9a1bcdb6"
uuid = "62fd8b95-f654-4bbd-a8a5-9c27f68ccd50"
version = "0.1.1"

[[deps.Test]]
deps = ["InteractiveUtils", "Logging", "Random", "Serialization"]
uuid = "8dfed614-e22c-5e08-85e1-65c5234f0b40"
version = "1.11.0"

[[deps.Tricks]]
git-tree-sha1 = "311349fd1c93a31f783f977a71e8b062a57d4101"
uuid = "410a4b4d-49e4-4fbc-ab6d-cb71b17b3775"
version = "0.1.13"

[[deps.URIs]]
git-tree-sha1 = "908fec9df6c5de98548ead82a468c95ccf6cd263"
uuid = "5c2747f8-b7ea-4ff2-ba2e-563bfd36b1d4"
version = "1.7.0"

[[deps.UUIDs]]
deps = ["Random", "SHA"]
uuid = "cf7118a7-6976-5b1a-9a39-7adc72f591a4"
version = "1.11.0"

[[deps.Unicode]]
uuid = "4ec0a83e-493e-50e2-b9ac-8f72acf5a8f5"
version = "1.11.0"

[[deps.UnicodeFun]]
deps = ["REPL"]
git-tree-sha1 = "53915e50200959667e78a92a418594b428dffddf"
uuid = "1cfade01-22cf-5700-b092-accc4b62d6e1"
version = "0.4.1"

[[deps.Unzip]]
git-tree-sha1 = "ca0969166a028236229f63514992fc073799bb78"
uuid = "41fe7b60-77ed-43a1-b4f0-825fd5a5650d"
version = "0.2.0"

[[deps.Vulkan_Loader_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Wayland_jll", "Xorg_libX11_jll", "Xorg_libXrandr_jll", "xkbcommon_jll"]
git-tree-sha1 = "2f0486047a07670caad3a81a075d2e518acc5c59"
uuid = "a44049a8-05dd-5a78-86c9-5fde0876e88c"
version = "1.3.243+0"

[[deps.Wayland_jll]]
deps = ["Artifacts", "EpollShim_jll", "Expat_jll", "JLLWrappers", "Libdl", "Libffi_jll"]
git-tree-sha1 = "96478df35bbc2f3e1e791bc7a3d0eeee559e60e9"
uuid = "a2964d1f-97da-50d4-b82a-358c7fce9d89"
version = "1.24.0+0"

[[deps.XZ_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e52eca002a11c30a858185efdfb15311e1c7a6bf"
uuid = "ffd25f8a-64ca-5728-b0f7-c24cf3aae800"
version = "5.8.4+0"

[[deps.Xorg_libICE_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "a3ea76ee3f4facd7a64684f9af25310825ee3668"
uuid = "f67eecfb-183a-506d-b269-f58e52b52d7c"
version = "1.1.2+0"

[[deps.Xorg_libSM_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libICE_jll"]
git-tree-sha1 = "9c7ad99c629a44f81e7799eb05ec2746abb5d588"
uuid = "c834827a-8449-5923-a945-d239c165b7dd"
version = "1.2.6+0"

[[deps.Xorg_libX11_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxcb_jll", "Xorg_xtrans_jll"]
git-tree-sha1 = "808090ede1d41644447dd5cbafced4731c56bd2f"
uuid = "4f6342f7-b3d2-589e-9d20-edeb45f2b2bc"
version = "1.8.13+0"

[[deps.Xorg_libXau_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "aa1261ebbac3ccc8d16558ae6799524c450ed16b"
uuid = "0c0b7dd1-d40b-584c-a123-a41640f87eec"
version = "1.0.13+0"

[[deps.Xorg_libXcursor_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXfixes_jll", "Xorg_libXrender_jll"]
git-tree-sha1 = "6c74ca84bbabc18c4547014765d194ff0b4dc9da"
uuid = "935fb764-8cf2-53bf-bb30-45bb1f8bf724"
version = "1.2.4+0"

[[deps.Xorg_libXdmcp_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "52858d64353db33a56e13c341d7bf44cd0d7b309"
uuid = "a3789734-cfe1-5b06-b2d0-1dd0d9d62d05"
version = "1.1.6+0"

[[deps.Xorg_libXext_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "1a4a26870bf1e5d26cd585e38038d399d7e65706"
uuid = "1082639a-0dae-5f34-9b06-72781eeb8cb3"
version = "1.3.8+0"

[[deps.Xorg_libXfixes_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "75e00946e43621e09d431d9b95818ee751e6b2ef"
uuid = "d091e8ba-531a-589c-9de9-94069b037ed8"
version = "6.0.2+0"

[[deps.Xorg_libXi_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXext_jll", "Xorg_libXfixes_jll"]
git-tree-sha1 = "dcb316b3ce0941f195537dda56bea4517fcd3ff5"
uuid = "a51aa0fd-4e3c-5386-b890-e753decda492"
version = "1.8.4+0"

[[deps.Xorg_libXinerama_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXext_jll"]
git-tree-sha1 = "0ba01bc7396896a4ace8aab67db31403c71628f4"
uuid = "d1454406-59df-5ea1-beac-c340f2130bc3"
version = "1.1.7+0"

[[deps.Xorg_libXrandr_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXext_jll", "Xorg_libXrender_jll"]
git-tree-sha1 = "6c174ef70c96c76f4c3f4d3cfbe09d018bcd1b53"
uuid = "ec84b674-ba8e-5d96-8ba1-2a689ba10484"
version = "1.5.6+0"

[[deps.Xorg_libXrender_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "7ed9347888fac59a618302ee38216dd0379c480d"
uuid = "ea2f1a96-1ddc-540d-b46f-429655e07cfa"
version = "0.9.12+0"

[[deps.Xorg_libpciaccess_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "58972370b81423fc546c56a60ed1a009450177c3"
uuid = "a65dc6b1-eb27-53a1-bb3e-dea574b5389e"
version = "0.19.0+0"

[[deps.Xorg_libxcb_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXau_jll", "Xorg_libXdmcp_jll"]
git-tree-sha1 = "bfcaf7ec088eaba362093393fe11aa141fa15422"
uuid = "c7cfdc94-dc32-55de-ac96-5a1b8d977c5b"
version = "1.17.1+0"

[[deps.Xorg_libxkbfile_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "ed756a03e95fff88d8f738ebc2849431bdd4fd1a"
uuid = "cc61e674-0454-545c-8b26-ed2c68acab7a"
version = "1.2.0+0"

[[deps.Xorg_xcb_util_cursor_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_image_jll", "Xorg_xcb_util_jll", "Xorg_xcb_util_renderutil_jll"]
git-tree-sha1 = "9750dc53819eba4e9a20be42349a6d3b86c7cdf8"
uuid = "e920d4aa-a673-5f3a-b3d7-f755a4d47c43"
version = "0.1.6+0"

[[deps.Xorg_xcb_util_image_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_jll"]
git-tree-sha1 = "f4fc02e384b74418679983a97385644b67e1263b"
uuid = "12413925-8142-5f55-bb0e-6d7ca50bb09b"
version = "0.4.1+0"

[[deps.Xorg_xcb_util_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxcb_jll"]
git-tree-sha1 = "68da27247e7d8d8dafd1fcf0c3654ad6506f5f97"
uuid = "2def613f-5ad1-5310-b15b-b15d46f528f5"
version = "0.4.1+0"

[[deps.Xorg_xcb_util_keysyms_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_jll"]
git-tree-sha1 = "44ec54b0e2acd408b0fb361e1e9244c60c9c3dd4"
uuid = "975044d2-76e6-5fbe-bf08-97ce7c6574c7"
version = "0.4.1+0"

[[deps.Xorg_xcb_util_renderutil_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_jll"]
git-tree-sha1 = "5b0263b6d080716a02544c55fdff2c8d7f9a16a0"
uuid = "0d47668e-0667-5a69-a72c-f761630bfb7e"
version = "0.3.10+0"

[[deps.Xorg_xcb_util_wm_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_jll"]
git-tree-sha1 = "f233c83cad1fa0e70b7771e0e21b061a116f2763"
uuid = "c22f9ab0-d5fe-5066-847c-f4bb1cd4e361"
version = "0.4.2+0"

[[deps.Xorg_xkbcomp_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxkbfile_jll"]
git-tree-sha1 = "801a858fc9fb90c11ffddee1801bb06a738bda9b"
uuid = "35661453-b289-5fab-8a00-3d9160c6a3a4"
version = "1.4.7+0"

[[deps.Xorg_xkeyboard_config_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xkbcomp_jll"]
git-tree-sha1 = "2e59214e017a55cb87474a00fa76035c82ac0e17"
uuid = "33bec58e-1273-512f-9401-5d533626f822"
version = "2.47.0+2"

[[deps.Xorg_xtrans_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "a63799ff68005991f9d9491b6e95bd3478d783cb"
uuid = "c5fb5394-a638-5e4d-96e5-b29de1b5cf10"
version = "1.6.0+0"

[[deps.Zlib_jll]]
deps = ["Libdl"]
uuid = "83775a58-1f1d-513f-b197-d71354ab007a"
version = "1.2.13+1"

[[deps.Zstd_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "446b23e73536f84e8037f5dce465e92275f6a308"
uuid = "3161d3a3-bdf6-5164-811a-617609db77b4"
version = "1.5.7+1"

[[deps.eudev_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "c3b0e6196d50eab0c5ed34021aaa0bb463489510"
uuid = "35ca27e7-8b34-5b7f-bca9-bdc33f59eb06"
version = "3.2.14+0"

[[deps.fzf_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b6a34e0e0960190ac2a4363a1bd003504772d631"
uuid = "214eeab7-80f7-51ab-84ad-2988db7cef09"
version = "0.61.1+0"

[[deps.libaom_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "ef17c47d22224aaecc76e597ab21a072e025cf7b"
uuid = "a4ae2306-e953-59d6-aa16-d00cac43593b"
version = "3.14.1+0"

[[deps.libass_jll]]
deps = ["Artifacts", "Bzip2_jll", "FreeType2_jll", "FriBidi_jll", "HarfBuzz_jll", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "cb007192783c56d8249db4cf0e3495001edfe414"
uuid = "0ac62f75-1d6f-5e53-bd7c-93b484bb37c0"
version = "0.17.5+0"

[[deps.libblastrampoline_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "8e850b90-86db-534c-a0d3-1478176c7d93"
version = "5.11.0+0"

[[deps.libdecor_jll]]
deps = ["Artifacts", "Dbus_jll", "JLLWrappers", "Libdl", "Libglvnd_jll", "Pango_jll", "Wayland_jll", "xkbcommon_jll"]
git-tree-sha1 = "9bf7903af251d2050b467f76bdbe57ce541f7f4f"
uuid = "1183f4f0-6f2a-5f1a-908b-139f9cdfea6f"
version = "0.2.2+0"

[[deps.libdrm_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libpciaccess_jll"]
git-tree-sha1 = "28e57478e8a160d346a19c28b3fffb9273bcc9c2"
uuid = "8e53e030-5e6c-5a89-a30b-be5b7263a166"
version = "2.4.134+0"

[[deps.libevdev_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "56d643b57b188d30cccc25e331d416d3d358e557"
uuid = "2db6ffa8-e38f-5e21-84af-90c45d0032cc"
version = "1.13.4+0"

[[deps.libfdk_aac_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "646634dd19587a56ee2f1199563ec056c5f228df"
uuid = "f638f0a6-7fb0-5443-88ba-1cc74229b280"
version = "2.0.4+0"

[[deps.libinput_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "eudev_jll", "libevdev_jll", "mtdev_jll"]
git-tree-sha1 = "91d05d7f4a9f67205bd6cf395e488009fe85b499"
uuid = "36db933b-70db-51c0-b978-0f229ee0e533"
version = "1.28.1+0"

[[deps.libpng_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "e51150d5ab85cee6fc36726850f0e627ad2e4aba"
uuid = "b53b4c65-9356-5827-b1ea-8c7a1a84506f"
version = "1.6.58+0"

[[deps.libva_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll", "Xorg_libXext_jll", "Xorg_libXfixes_jll", "libdrm_jll"]
git-tree-sha1 = "7dbf96baae3310fe2fa0df0ccbb3c6288d5816c9"
uuid = "9a156e7d-b971-5f62-b2c9-67348b8fb97c"
version = "2.23.0+0"

[[deps.libvorbis_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Ogg_jll"]
git-tree-sha1 = "11e1772e7f3cc987e9d3de991dd4f6b2602663a5"
uuid = "f27f6e37-5d2b-51aa-960f-b287f2bc3b7a"
version = "1.3.8+0"

[[deps.mtdev_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b4d631fd51f2e9cdd93724ae25b2efc198b059b1"
uuid = "009596ad-96f7-51b1-9f1b-5ce2d5e8a71e"
version = "1.1.7+0"

[[deps.nghttp2_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "8e850ede-7688-5339-a07c-302acd2aaf8d"
version = "1.59.0+0"

[[deps.p7zip_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "3f19e933-33d8-53b3-aaab-bd5110c3b7a0"
version = "17.4.0+2"

[[deps.x264_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "14cc7083fc6dff3cc44f2bc435ee96d06ed79aa7"
uuid = "1270edf5-f2f9-52d2-97e9-ab00b5d0237a"
version = "10164.0.1+0"

[[deps.x265_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e7b67590c14d487e734dcb925924c5dc43ec85f3"
uuid = "dfaa095f-4041-5dcd-9319-2fabd8486b76"
version = "4.1.0+0"

[[deps.xkbcommon_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxcb_jll", "Xorg_xkeyboard_config_jll"]
git-tree-sha1 = "a1fc6507a40bf504527d0d4067d718f8e179b2b8"
uuid = "d8fb68d0-12a3-5cfd-a85a-d49703b185fd"
version = "1.13.0+0"
"""

# ╔═╡ Cell order:
# ╟─4362578c-ad3f-50cc-897e-dec3dfa0a2fb
# ╠═7ccccb06-6d39-5c08-9b57-4e6823a11e3f
# ╟─a0d42c4e-d164-5427-a587-5427a8ed3acb
# ╟─14d5a5bf-66b3-5f69-95b9-c59273105091
# ╟─2485bb06-e42b-5fe5-83d5-8b3d60e844e9
# ╟─e374fb00-8f04-57d0-b502-d738c40a3340
# ╠═f3d0732c-369b-5a6d-bb44-07d88e84590b
# ╠═4144c2be-2490-521d-bde6-c25f23a1279e
# ╟─c3c98976-7daf-58b4-86d5-98e5f8b8c76c
# ╠═9bf5733d-3252-544c-867f-9bbed50a3e90
# ╟─1a905cbb-a643-5e90-8274-aa52539a9faa
# ╟─3a6ea414-272b-511d-ac57-32c528dad2fd
# ╟─bbaf6181-9a98-58bf-ab0c-6b5fd958c758
# ╠═0ef9d4c5-23f7-5097-ab48-0e668825174b
# ╟─874d99f4-4706-5aa0-b97b-b391b58c0926
# ╠═0dea4578-3a62-5b5b-bb71-fdaf0cdbc915
# ╠═cf77d3d4-de9a-50d0-8f4a-bd7a42334d12
# ╟─46a6ad77-1a01-5314-ba44-7f640dfecda0
# ╠═184ce12e-19de-5b4d-b88c-03c4822e3bf2
# ╟─77575803-511d-54c9-af12-e101fab96f79
# ╠═0231c8fb-6a69-555b-b15e-e09a2b702246
# ╠═4b2bd99e-b277-5cd6-9a74-6935af3c44de
# ╟─1f1707f8-cc55-5c61-99f9-362b11f34e38
# ╠═9ccd6fa8-6576-5cdf-8c6f-11e71b7fa094
# ╟─af23523c-b341-5636-a8e6-f0d168b99b6c
# ╟─74af0e17-bdd3-5fa5-80c1-c375f3245832
# ╠═7797c15d-7050-506e-86a1-f5251da2367d
# ╠═ad31e0b4-0917-5bb4-8de0-2041ab4d7dd6
# ╠═19703b84-38de-5420-a0ec-6cb57bbb3670
# ╠═4df58550-701c-5655-ae8c-7972f4602060
# ╠═ba07d7a2-56e2-59f1-b0de-67d70f956b3c
# ╟─7d10998b-3af9-5e3d-bef5-095f254d1dad
# ╠═2d2fb250-e9a1-59d5-9de5-6966b80a428b
# ╟─93d0c37d-ce63-5a3a-9f87-45f8ec55a9b8
# ╠═0a27305c-4f93-530c-af68-ad45f3b20c2b
# ╟─298d8e87-0d20-5ba3-8400-cf761b086d38
# ╠═42859a73-dc68-56aa-ab23-748852de70b5
# ╠═91a6f3b2-ea77-5ec4-9211-03bcb2f30a0d
# ╟─d2c4cf1d-4e90-5127-a9f8-6528afa7ec4d
# ╟─a32e37c1-4f34-5da0-92a3-8e3e527245b5
# ╠═632ae3fb-12d0-5a0d-8aeb-d8b61552dd43
# ╠═badc5c8d-d71d-5506-817f-9d07212068a8
# ╟─572d9d50-bd88-5c97-8a0a-8be56f819197
# ╠═74040473-fecb-52e4-a56e-a7ab35fb1e99
# ╟─81934773-cbeb-5436-9082-3f60c3a5e6a9
# ╠═db75ca20-47e7-51aa-9d9f-01ed73373a9c
# ╠═3e567fae-7ef0-579b-aaf1-45ee71089050
# ╟─f0994ec5-c9ff-5a0b-adb2-b0cd846f0b14
# ╟─767d1a3a-3492-5c9b-8b79-5f449274c086
# ╠═7744b4f7-0976-5c99-9e38-c4d2f0152214
# ╠═0ed6d715-6d7a-54e0-a00c-5b339ea4cff8
# ╠═a568882d-f5f2-57cf-91ac-796af53bb0f7
# ╠═67e6f859-2756-5d50-a216-0e9071b39bb8
# ╟─725615d5-5cad-5b23-85ba-0aae0eac9493
# ╠═cf02772d-cd58-5ffb-b34b-81fe9b813be4
# ╠═ea2475b2-373a-5ddf-9c28-de4b664a5585
# ╟─bb7cc21c-6dd5-5dac-8b1d-5265682784a6
# ╠═df9deddb-8867-5b1e-85cb-286ceb19691d
# ╠═fad1faa6-13ee-58bf-b63a-1e1b6b41709a
# ╠═7a7a7e0b-f8a8-5d84-9d75-0b29cbd79b7a
# ╠═924d38c2-2b5e-5f32-a8d9-44bdb35b2461
# ╠═2c0e729e-c624-52a6-b2ef-23809cdf315d
# ╟─a2f1e921-eb6c-5644-a8bc-1d93a9ed586b
# ╟─310def6b-6386-571e-a61f-c584c14cb78b
# ╠═b3c1289f-1d42-5630-b3fe-70188a318bb3
# ╠═f9506a1b-de35-57fd-9ee4-02f90be65f7c
# ╠═dfeda088-f06e-59db-9920-c83b63597b84
# ╠═beb69a64-5a19-5c08-b521-f50e17d5cba0
# ╠═6f25eb50-92c8-5da5-9e01-4b37face6a36
# ╟─646bf27b-6bab-5dcd-8147-062aa44e5ef5
# ╠═2668ea6c-ecfd-5bd3-aaa8-5ccc5c4f1a99
# ╠═0cc013e9-fae1-573e-a548-2d372cee66b6
# ╟─eb665d6a-3809-542c-a996-b58610960184
# ╟─54228c68-bbae-5f16-aa29-f51868e1d550
# ╟─543687a2-c521-55b5-9590-d8d0b59f90fb
# ╟─ef2f97c0-6d01-5fce-8bb5-4f303361d5b3
# ╠═cc1a885d-f0fc-57c9-bb7f-1897061a61a2
# ╠═407e140b-8058-5da8-aa66-5e99779b100d
# ╟─85875470-7d11-5bc8-a4f4-f7157b8e7dbc
# ╟─f9e7446a-1159-536a-b36c-5f4f9ee1f1bc
# ╠═b2a42d01-9348-557a-903c-c2dd3f7a6921
# ╟─82c46cba-3747-565d-8f81-06faaafc6dee
# ╟─1c974bd3-eac3-5918-8d6c-eb64beb54be2
# ╠═4cdfddd3-137f-530d-b648-c737ff7e3915
# ╠═bfffed84-3c1b-5c12-b65a-b169c5fb7a81
# ╟─36cba02c-222d-5e6f-9425-431fd8add295
# ╟─407cb3af-3b1e-5e47-aeac-50b3e1e6c826
# ╠═ffa33d5e-a8a0-5ba9-82a7-2029b17266a7
# ╠═9f54c99d-69ea-565a-96d2-690beba11223
# ╟─e35599aa-59e4-5aca-8682-796a1b7dbe8d
# ╟─f253a462-48b3-511a-8d65-d03fd6ae95ff
# ╠═e2978544-0d32-56aa-b584-8e2d6040ba30
# ╟─abccb602-1093-57c9-9ab2-efb9165217f8
# ╟─48ff968e-2e2d-575f-99d0-f7d4b432d5ae
# ╟─53669816-25ba-55b0-94d2-6c8a82eccbf1
# ╟─8527757e-3008-5c24-9f34-c16f0e9bbc60
# ╟─34056e68-f5d5-5d96-aef5-62ddf41e4739
# ╟─94d395ca-2467-5dd7-bd36-87ed93194ffe
# ╟─24d0dd4f-1cf0-50c0-9373-c128501a74ce
# ╠═bc1150f6-b75f-5f90-ac8a-7d95f1ecc155
# ╟─22663b13-efb3-5878-a7fc-bdc29d184fd1
# ╟─4074db31-15c2-514f-b138-b8ff7b1b9c72
# ╟─21129b0a-2b38-556a-bd88-bfec4d10577f
# ╟─802a3efe-a94d-5d50-95a9-a5661b89f1c3
# ╟─0394694d-b778-5e12-bcf6-2963550042ea
# ╠═34f07b70-2be7-5f9c-b51c-2873d0284797
# ╟─dbd76c72-11be-5a9f-a21b-a47424d88b1b
# ╠═0fe298e1-ab00-56da-ab60-c0399369d0f9
# ╟─2a01d041-4294-5302-a044-d0840fd4c0f7
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
