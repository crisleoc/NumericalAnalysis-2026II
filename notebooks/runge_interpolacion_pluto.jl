### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 22463ea4-0478-45f0-ba9c-9c23bf70c10b
begin
	ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")
	using Plots
	using LinearAlgebra
	using FastGaussQuadrature
	using Printf
	using Statistics

	setprecision(BigFloat, 512)
	gr(size = (840, 440), dpi = 120)
end

# ╔═╡ c698d826-e3f6-4f49-9df2-86d10109aa0b
md"""
# ¿Qué decide si interpolar en nodos equiespaciados diverge?
### El fenómeno de Runge más allá del ejemplo clásico

**Pregunta de investigación:**  
Para la familia de funciones
$$f_c(x) = \frac{1}{1 + (x/c)^2}, \qquad x \in [-1, 1], \quad c > 0,$$
1. ¿Existe un valor crítico $c^*$ que separe la convergencia de la divergencia al interpolar en nodos equiespaciados?
2. ¿Cómo se relaciona $c^*$ con la distancia de las singularidades complejas $\pm i c$ al intervalo $[-1, 1]$?
3. ¿Cómo se compara el desempeño de los nodos equiespaciados frente a **raíces de Chebyshev**, **extremos de Chebyshev** y **nodos de Legendre**?

**Hipótesis a contrastar (Trefethen, Cap. 13):**  
La frontera de la *región de Runge* en el plano complejo cruza el eje imaginario cerca de $\pm 0.5255\,i$. Por tanto, para $c > c^* \approx 0.5255$ la interpolación equiespaciada converge (en aritmética exacta), mientras que para $c < c^*$ diverge exponencialmente.

**Guía del cuadernillo:**
* **Sección 1:** Marco teórico clásico (cotas de error de Kincaid & Cheney) y análisis en el plano complejo (teoría de potencial de Trefethen).
* **Sección 2:** Implementación de los cuatro esquemas de nodos y de la interpolación baricéntrica estable en `Float64` y `BigFloat` (512 bits) para separar la divergencia matemática del error de redondeo.
* **Sección 3:** Experimento 1 — barrido en $c$ y grado $n$, estimación empírica de tasas geométricas $\gamma(c)$ y verificación de la región de Runge en $\mathbb{C}$.
* **Sección 4:** Experimento 2 — descomposición de la cota del Teorema 2 de Kincaid (polinomio nodal y derivadas de orden alto vía integral de Cauchy).
* **Sección 5:** Experimento 3 — reproducción y análisis de los ejercicios de Kincaid (**CP 6.2.1**, **CP 6.4.8** y **Problema 6.1.36**).
* **Sección 6:** Síntesis de conclusiones verificadas experimentalmente.
"""

# ╔═╡ 48742f9c-3471-4b26-a12a-376a99938b05
md"""
## 1. Marco Teórico: Kincaid & Cheney (§6.1) y Trefethen (Caps. 11–13)

### 1.1 Cota del error y selección óptima de nodos (Kincaid §6.1)
* **Teorema 2 (Error de interpolación polinomial):** Si $f \in C^{n+1}[a,b]$ y $p_n$ interpola a $f$ en $n+1$ nodos distintos $x_0, \dots, x_n \in [a,b]$, entonces para cada $x \in [a,b]$ existe $\xi_x \in (a,b)$ tal que:
  $$f(x) - p_n(x) = \frac{f^{(n+1)}(\xi_x)}{(n+1)!} \prod_{i=0}^{n} (x - x_i).$$
  Esta identidad descompone el error en dos piezas: la suavidad de la función ($\frac{f^{(n+1)}(\xi_x)}{(n+1)!}$) y la geometría de los nodos a través del **polinomio nodal** $\omega_{n+1}(x) = \prod_{i=0}^n (x - x_i)$.
* **Teorema 5 (Nodos de Chebyshev):** Al elegir las raíces de $T_{n+1}(x)$, $x_i = \cos\!\left(\frac{2i+1}{2n+2}\pi\right)$, se minimiza $\max_{|x|\le 1} \prod_{i=0}^n |x - x_i| = 2^{-n}$, obteniendo:
  $$|f(x) - p_n(x)| \le \frac{1}{2^n (n+1)!} \max_{|t|\le 1} |f^{(n+1)}(t)|.$$
  Los nodos se concentran cerca de los extremos $\pm 1$, evitando las oscilaciones de gran amplitud propias del espaciado uniforme.
* **Teorema 6 (Faber) y Teorema 7:** Para *cualquier* esquema fijo de nodos en $[a,b]$ existe al menos una función continua $f \in C[a,b]$ cuyos interpolantes no convergen uniformemente (Faber); sin embargo, para *cada* $f \in C[a,b]$ existe alguna sucesión de nodos que sí converge (Teorema 7). La convergencia de interpolantes de Chebyshev/Legendre está garantizada cuando $f$ posee un mínimo de suavidad (por ejemplo, Lipschitz o analítica en $[-1, 1]$).

### 1.2 Teoría de potencial y región de Runge (Trefethen Caps. 12–13)
Aunque $f_c(x) = (1 + (x/c)^2)^{-1}$ es infinitamente derivable en todo $\mathbb{R}$, su extensión compleja $f_c(z)$ tiene polos simples en $z = \pm i c$. La teoría de potencial explica cuándo esas singularidades provocan divergencia:
* **Nodos equiespaciados:** Convergen a la densidad uniforme $\mu(\tau) = \frac{1}{2}$ en $[-1,1]$, cuyo potencial logarítmico es:
  $$u(s) = -1 + \frac{1}{2}\operatorname{Re}\big[(s+1)\log(s+1) - (s-1)\log(s-1)\big].$$
  En $[-1, 1]$, $u(x)$ no es constante: alcanza su mínimo $u(0) = -1$ en el centro y su máximo $u(\pm 1) = -1 + \log 2 \approx -0.30685$ en los extremos. La curva equipotencial que pasa por $\pm 1$, dada por $u(s) = -1 + \log 2$, delimita la **región de Runge** y cruza el eje imaginario en $\pm 0.52552491457\dots\,i$.
  * Si $c < y^*$ (polos $\pm ic$ **dentro** de la región de Runge, donde $u(\pm ic) < u(\pm 1)$), el error crece asintóticamente como $\exp\!\big(n\,[u(\pm 1) - u(ic)]\big) \to \infty$ cerca de $x = \pm 1$.
  * Si $c > y^*$ (polos **fuera** de la región de Runge), en aritmética exacta $p_n \to f_c$ exponencialmente sobre todo $[-1, 1]$.
* **Nodos de Chebyshev y Legendre:** Convergen a la medida de equilibrio $\mu(\tau) = \frac{1}{\pi\sqrt{1-\tau^2}}$, cuyo potencial es *constante* en $[-1,1]$ y cuyas equipotenciales son las **elipses de Bernstein** $E_\rho$ (con focos en $\pm 1$ y suma de semiejes $\rho > 1$). Para polos en $\pm i c$, la mayor elipse analítica tiene parámetro $\rho = c + \sqrt{c^2 + 1} > 1$ para cualquier $c > 0$, por lo que el error decae siempre como $\mathcal{O}(\rho^{-n})$.
"""

# ╔═╡ 1097d037-e137-48a3-bf2a-b400f46a7e03
md"""
## 2. Generación de Nodos e Interpolación Baricéntrica Estable

Para evitar la inestabilidad de resolver sistemas de Vandermonde o usar la forma estándar de Lagrange, implementamos la **segunda fórmula baricéntrica**:
$$p_n(x) = \frac{\sum_{j=0}^{n} \frac{w_j}{x - x_j} f(x_j)}{\sum_{j=0}^{n} \frac{w_j}{x - x_j}}, \qquad w_j = \frac{1}{\prod_{k \ne j} (x_j - x_k)}.$$

**Detalles de lo implementado en las celdas siguientes:**
1. **Generadores de nodos (`nodos_*`):** Construyen $n+1$ nodos (polinomio de grado $\le n$) para los 4 esquemas: equiespaciados en $[a,b]$, raíces de Chebyshev, extremos de Chebyshev (Chebyshev-Lobatto) y nodos de Gauss-Legendre obtenidos con `FastGaussQuadrature.gausslegendre(n+1)`.
2. **Cálculo estable de pesos (`pesos_baricentricos` y `pesos_baricentricos_legendre`):**
   * Si la malla es equiespaciada, el algoritmo la detecta automáticamente y calcula los pesos exactos $w_j \propto (-1)^j \binom{n}{j}$ mediante `BigFloat(binomial(big(n), j))`, evitando errores en el producto de diferencias.
   * Para mallas no uniformes generales (como Chebyshev), aplica el **reescalamiento de capacidad** $C = 4 / (b - a)$ propuesto por Berrut & Trefethen (2004) dentro de cada factor $C(x_j - x_k)$, de modo que los productos permanezcan acotados incluso para $n$ grande.
   * Para Legendre, además del cálculo directo por producto, `pesos_baricentricos_legendre` usa la identidad exacta $w_j = (-1)^j \sqrt{(1 - x_j^2)\,w^{\text{quad}}_j}$ a partir de los pesos de cuadratura devueltos por `gausslegendre(n+1)`.
3. **Evaluación libre de singularidades (`evaluar_baricentrica`):** Soporta tanto `Float64` como `BigFloat`. Cuando un punto de evaluación coincide con un nodo (`x_eval == x_nodes[j]`) o la diferencia produce desbordamiento en el cociente `w_j / (x_eval - x_nodes[j])`, la función devuelve directamente `f_nodes[j]` para impedir indeterminaciones del tipo `Inf/Inf = NaN`.

> **Nota sobre aritmética extendida (`setprecision(BigFloat, 512)`):** En nodos equiespaciados, la constante de Lebesgue crece como $\Lambda_n \sim \frac{2^{n+1}}{e\,n\log n}$ (el mismo orden $O(2^n)$ que los pesos $\binom{n}{j}$). En `Float64` (~53 bits), los errores de redondeo se amplifican hasta destruir la precisión alrededor de $n \approx 50$. Al fijar `BigFloat` con **512 bits** (~154 dígitos decimales), podemos llevar los experimentos incluso hasta $n = 220$ manteniendo un margen de error de redondeo inferior a $2^{220-512} \approx 10^{-88}$, separando limpiamente la **divergencia matemática** de la **inestabilidad de punto flotante**.
"""

# ╔═╡ c1927fd1-0fb0-4ab1-af4b-c980362b003d
begin
	# Generadores de n+1 nodos (grado <= n) en [a, b] (por defecto [-1, 1])
	function nodos_equiespaciados(n::Int; T=Float64, a=-1, b=1)
		return collect(range(T(a), T(b), length=n+1))
	end

	function nodos_chebyshev_raices(n::Int; T=Float64)
		return [cos(T(2i + 1) * T(π) / T(2n + 2)) for i in 0:n]
	end

	function nodos_chebyshev_extremos(n::Int; T=Float64)
		return [cos(T(i) * T(π) / T(n)) for i in 0:n]
	end

	function nodos_legendre(n::Int; T=Float64)
		x, _ = gausslegendre(n + 1)
		return T === Float64 ? x : T.(x)
	end
end

# ╔═╡ 85064956-0e24-449d-9110-7f1fa3242f6d
begin
	"""
	    pesos_baricentricos(x)

	Calcula los pesos baricéntricos w_j = 1 / ∏_{k ≠ j} (x_j - x_k) (salvo factor constante),
	soportando Float64 y BigFloat.
	- Si los nodos son equiespaciados, usa los pesos exactos (-1)^j * binomial(big(n), j) en BigFloat.
	- Para distribuciones generales, aplica el reescalamiento de capacidad C = 4 / (b - a)
	  de Berrut & Trefethen (2004) para evitar desbordamiento o subdesbordamiento.
	"""
	function pesos_baricentricos(x::AbstractVector{T}) where T<:AbstractFloat
		n = length(x) - 1
		n == 0 && return [one(T)]

		# Detección de malla equiespaciada
		d = diff(x)
		h = (x[end] - x[1]) / T(n)
		tol = 64 * eps(real(T)) * max(one(real(T)), abs(h))
		if !iszero(h) && all(di -> abs(di - h) <= tol, d)
			w_big = [((-1)^j) * BigFloat(binomial(big(n), j)) for j in 0:n]
			if T <: BigFloat
				return T.(w_big)
			else
				m = maximum(abs, w_big)
				return m > floatmax(T) ? T.(w_big ./ m) : T.(w_big)
			end
		end

		# Fórmula general con factor de capacidad C = 4 / (b - a)
		a, b = extrema(x)
		C = T(4) / (b - a)
		w = Vector{T}(undef, n + 1)
		@inbounds for j in 1:(n + 1)
			p = one(T)
			xj = x[j]
			for k in 1:(n + 1)
				if k != j
					p *= C * (xj - x[k])
				end
			end
			w[j] = one(T) / p
		end
		return w
	end

	"""
	    pesos_baricentricos_legendre(n; T=Float64)

	Obtiene nodos y pesos baricéntricos de Gauss-Legendre directamente a partir de
	`FastGaussQuadrature.gausslegendre(n+1)` mediante la relación
	w_j = (-1)^j * sqrt((1 - x_j^2) * w_quad_j).
	"""
	function pesos_baricentricos_legendre(n::Int; T=Float64)
		x, wq = gausslegendre(n + 1)
		w = [((-1)^j) * sqrt((1 - x[j + 1]^2) * wq[j + 1]) for j in 0:n]
		return T === Float64 ? (x, w) : (T.(x), T.(w))
	end

	"""
	    evaluar_baricentrica(x_nodes, f_nodes, w, x_eval)

	Evalúa p_n(x_eval) con la segunda fórmula baricéntrica estable:
	    p_n(x) = ∑ (w_j / (x - x_j)) f_j / ∑ (w_j / (x - x_j))
	Retorna directamente f_nodes[j] cuando x_eval coincide con x_nodes[j] (evitando Inf/Inf).
	Acepta tanto un escalar como un vector de puntos de evaluación.
	"""
	function evaluar_baricentrica(x_nodes::AbstractVector{T}, f_nodes::AbstractVector{T}, w::AbstractVector{T}, x_eval::T) where T<:AbstractFloat
		num = zero(T)
		den = zero(T)
		@inbounds for j in eachindex(x_nodes, f_nodes, w)
			diff = x_eval - x_nodes[j]
			if iszero(diff)
				return f_nodes[j]
			end
			term = w[j] / diff
			if isinf(term)
				return f_nodes[j]
			end
			num += term * f_nodes[j]
			den += term
		end
		return num / den
	end

	function evaluar_baricentrica(x_nodes::AbstractVector, f_nodes::AbstractVector, w::AbstractVector, x_eval::Number)
		T = promote_type(eltype(x_nodes), eltype(f_nodes), eltype(w), typeof(x_eval))
		return evaluar_baricentrica(T.(x_nodes), T.(f_nodes), T.(w), T(x_eval))
	end

	function evaluar_baricentrica(x_nodes::AbstractVector, f_nodes::AbstractVector, w::AbstractVector, x_eval::AbstractVector)
		T = promote_type(eltype(x_nodes), eltype(f_nodes), eltype(w), eltype(x_eval))
		xn = eltype(x_nodes) === T ? x_nodes : T.(x_nodes)
		fn = eltype(f_nodes) === T ? f_nodes : T.(f_nodes)
		wn = eltype(w) === T ? w : T.(w)
		return [evaluar_baricentrica(xn, fn, wn, T(xq)) for xq in x_eval]
	end
end

# ╔═╡ a91b3c4d-2e5f-41a8-9b0c-112233445501
let
	# Verificación unitaria: coincidencia exacta en nodos (sin Inf/Inf) y pesos de Legendre
	n_test = 20
	x_eq = nodos_equiespaciados(n_test; T=BigFloat)
	w_eq = pesos_baricentricos(x_eq)
	f_eq = sin.(x_eq)
	err_nodo = maximum(abs.(evaluar_baricentrica(x_eq, f_eq, w_eq, x_eq) .- f_eq))

	x_leg, w_leg_quad = pesos_baricentricos_legendre(n_test)
	w_leg_prod = pesos_baricentricos(x_leg)
	ratio = w_leg_prod ./ w_leg_quad
	rel_std_leg = std(ratio) / abs(mean(ratio))

	s_err = @sprintf("%.2e", Float64(err_nodo))
	s_leg = @sprintf("%.2e", rel_std_leg)
	Markdown.parse("""
	**Verificación unitaria de la implementación baricéntrica (n = $n_test):**
	* **Coincidencia exacta en nodos:** al evaluar \$p_{20}(x)\$ exactamente sobre los propios nodos equiespaciados de `BigFloat` (donde la fórmula ingenua produciría `Inf/Inf`), el error máximo observado es `$s_err`, confirmando que la rama de salvaguarda funciona sin `NaN` ni pérdida de precisión.
	* **Pesos de Legendre:** al comparar los pesos obtenidos por el producto baricéntrico directo frente a la fórmula analítica basada en los pesos de cuadratura de `FastGaussQuadrature.gausslegendre(n+1)`, la desviación relativa de proporcionalidad es `$s_leg` (precisión de máquina en `Float64`).
	""")
end

# ╔═╡ 359ce03a-41e3-4d23-b9de-9891bbf44c99
md"""
## 3. Experimento 1: Umbral Crítico $c^*$ y Tasas Geométricas ($n = 4, \dots, 60$)

En este experimento ponemos a prueba la hipótesis del umbral $c^*$ comparando los cuatro tipos de nodos sobre la familia $f_c(x) = \frac{1}{1 + (x/c)^2}$:

**Diseño computacional implementado:**
1. **Medición del error uniforme:** Para cada grado par $n \in \{4, 6, \dots, 60\}$ y cada parámetro $c \in \{0.2, 0.4, 0.50, 0.52, 0.53, 0.60, 1.0\}$, se evalúa $\|f_c - p_n\|_\infty \approx \max_{x \in \mathcal{M}} |f_c(x) - p_n(x)|$ sobre una malla fina $\mathcal{M}$ de **2001 puntos equiespaciados** en $[-1, 1]$.
2. **Aislamiento del redondeo:** En nodos equiespaciados se ejecuta tanto en `BigFloat` (512 bits, vía `matriz_baricentrica`, que precalcula los cocientes $w_j/(x_{\text{eval}} - x_j)$ una sola vez por grado $n$ para acelerar el barrido en $c$ sin alterar el resultado aritmético) como en `Float64`. Para raíces de Chebyshev, extremos de Chebyshev y Legendre basta `Float64`, dado que su constante de Lebesgue crece solo como $\mathcal{O}(\log n)$ o $\mathcal{O}(\sqrt{n})$.
3. **Contraste con la teoría:** En las gráficas `semilogy` ($E_n$ vs. $n$), superponemos la recta teórica $\propto \rho^{-n}$ con $\rho = c + \sqrt{c^2+1}$ para verificar que Chebyshev y Legendre siguen la pendiente asintótica de Bernstein.
4. **Regresión de $\gamma(c)$ y cruce $c^*$:** Ajustamos $\log E_n \approx \alpha(c) n + \beta$ por mínimos cuadrados en nodos equiespaciados (`BigFloat`) para obtener la tasa geométrica empírica $\gamma(c) = e^{\alpha(c)}$ y localizar dónde $\gamma(c^*) = 1$.
"""

# ╔═╡ 57e8f99d-9fc7-4e43-9185-06a328fc2426
begin
	f_runge(x, c) = 1 / (1 + (x / c)^2)

	# Helper interno para evaluar múltiples funciones f_nodes sobre la misma malla y nodos
	# reutilizando los cocientes baricéntricos K_{ij} = w_j / (x_eval[i] - x_nodes[j]).
	function matriz_baricentrica(x_nodes::AbstractVector{T}, w::AbstractVector{T}, x_eval::AbstractVector{T}) where T<:AbstractFloat
		m = length(x_eval)
		np1 = length(x_nodes)
		K = zeros(T, m, np1)
		row_den = Vector{T}(undef, m)
		hit_node = zeros(Int, m)
		@inbounds for i in 1:m
			xi = x_eval[i]
			den = zero(T)
			hit = 0
			for j in 1:np1
				diff = xi - x_nodes[j]
				if iszero(diff)
					hit = j
					break
				end
				term = w[j] / diff
				if isinf(term)
					hit = j
					break
				end
				K[i, j] = term
				den += term
			end
			hit_node[i] = hit
			row_den[i] = den
		end
		return K, row_den, hit_node
	end

	function evaluar_con_matriz(K::Matrix{T}, row_den::Vector{T}, hit_node::Vector{Int}, f_nodes::AbstractVector{T}) where T<:AbstractFloat
		num = K * f_nodes
		p = Vector{T}(undef, length(row_den))
		@inbounds for i in eachindex(p)
			j = hit_node[i]
			p[i] = j > 0 ? f_nodes[j] : (num[i] / row_den[i])
		end
		return p
	end

	ns_exp1 = collect(4:2:60)
	cs_exp1 = [0.2, 0.4, 0.50, 0.52, 0.53, 0.60, 1.0]

	exp1_data = let
		x_eval_f64 = collect(range(-1.0, 1.0, length=2001))
		x_eval_bf  = collect(range(BigFloat(-1), BigFloat(1), length=2001))

		errs_eq_bf  = Dict(c => Float64[] for c in cs_exp1)
		errs_eq_f64 = Dict(c => Float64[] for c in cs_exp1)
		errs_cr     = Dict(c => Float64[] for c in cs_exp1)
		errs_ce     = Dict(c => Float64[] for c in cs_exp1)
		errs_leg    = Dict(c => Float64[] for c in cs_exp1)

		for n in ns_exp1
			# Equiespaciados BigFloat (reutilizando matriz baricéntrica para todos los c)
			xn_eq_bf = nodos_equiespaciados(n; T=BigFloat)
			wn_eq_bf = pesos_baricentricos(xn_eq_bf)
			K_bf, den_bf, hit_bf = matriz_baricentrica(xn_eq_bf, wn_eq_bf, x_eval_bf)

			# Nodos Float64
			xn_eq_64 = nodos_equiespaciados(n; T=Float64)
			wn_eq_64 = pesos_baricentricos(xn_eq_64)
			xn_cr = nodos_chebyshev_raices(n; T=Float64)
			wn_cr = pesos_baricentricos(xn_cr)
			xn_ce = nodos_chebyshev_extremos(n; T=Float64)
			wn_ce = pesos_baricentricos(xn_ce)
			xn_lg, wn_lg = pesos_baricentricos_legendre(n)

			for c in cs_exp1
				c_bf = BigFloat(c)
				f_ex_bf = f_runge.(x_eval_bf, c_bf)
				fn_eq_bf = f_runge.(xn_eq_bf, c_bf)
				p_eq_bf = evaluar_con_matriz(K_bf, den_bf, hit_bf, fn_eq_bf)
				push!(errs_eq_bf[c], max(Float64(maximum(abs.(f_ex_bf .- p_eq_bf))), 1e-30))

				f_ex_64 = f_runge.(x_eval_f64, c)
				p_eq_64 = evaluar_baricentrica(xn_eq_64, f_runge.(xn_eq_64, c), wn_eq_64, x_eval_f64)
				p_cr    = evaluar_baricentrica(xn_cr, f_runge.(xn_cr, c), wn_cr, x_eval_f64)
				p_ce    = evaluar_baricentrica(xn_ce, f_runge.(xn_ce, c), wn_ce, x_eval_f64)
				p_lg    = evaluar_baricentrica(xn_lg, f_runge.(xn_lg, c), wn_lg, x_eval_f64)

				push!(errs_eq_f64[c], max(maximum(abs.(f_ex_64 .- p_eq_64)), 1e-17))
				push!(errs_cr[c],     max(maximum(abs.(f_ex_64 .- p_cr)), 1e-17))
				push!(errs_ce[c],     max(maximum(abs.(f_ex_64 .- p_ce)), 1e-17))
				push!(errs_leg[c],    max(maximum(abs.(f_ex_64 .- p_lg)), 1e-17))
			end
		end
		(eq_bf=errs_eq_bf, eq_f64=errs_eq_f64, cr=errs_cr, ce=errs_ce, leg=errs_leg)
	end
end

# ╔═╡ b712c8d3-4f1a-49e2-8b31-223344556602
let
	# Gráficas semilogy de E_n vs n para todos los c y tasa teórica rho^(-n)
	subplots = Plots.Plot[]
	for (idx, c) in enumerate(cs_exp1)
		ρ = c + sqrt(c^2 + 1)
		teor_rho = 2.0 .* ρ .^ (-ns_exp1)
		# Recortar la referencia teórica donde cae debajo de 1e-16 para claridad visual
		teor_rho = [max(v, 1e-17) for v in teor_rho]

		show_leg = (idx == 1) ? :topright : false
		plt = plot(
			ns_exp1, exp1_data.eq_bf[c];
			yscale=:log10, lw=2.3, color=:crimson,
			label="Equiespaciados (BigFloat)",
			title=@sprintf("c = %.2f (ρ = %.3f)", c, ρ),
			xlabel=(idx > 4 ? "Grado n" : ""),
			ylabel=(mod1(idx, 4) == 1 ? "Error máx Eₙ" : ""),
			legend=show_leg,
			ylims=(1e-17, max(1e2, maximum(exp1_data.eq_bf[c]) * 2)),
			minorgrid=true
		)
		plot!(plt, ns_exp1, exp1_data.eq_f64[c]; lw=1.6, ls=:dash, color=:darkorange, label="Equiespaciados (Float64)")
		plot!(plt, ns_exp1, exp1_data.cr[c];     lw=2.0, color=:royalblue, label="Chebyshev raíces")
		plot!(plt, ns_exp1, exp1_data.ce[c];     lw=1.8, ls=:dot, color=:teal, label="Chebyshev extremos")
		plot!(plt, ns_exp1, exp1_data.leg[c];    lw=1.8, ls=:dashdot, color=:purple, label="Legendre")
		plot!(plt, ns_exp1, teor_rho;            lw=1.4, ls=:dash, color=:black, label="Cota ~ ρ⁻ⁿ")
		push!(subplots, plt)
	end

	# Panel extra de leyenda explicativa / síntesis
	p_info = plot(framestyle=:none, ticks=false, showaxis=false, xlims=(0,1), ylims=(0,1))
	annotate!(p_info, 0.5, 0.55, text(
		"Observaciones:\n• c < c* ≈ 0.5255: Equi diverge.\n• c > c*: Equi (BigFloat) converge,\n  pero Float64 explota por O(2ⁿ).\n• Cheb / Legendre: siempre O(ρ⁻ⁿ).",
		9, :center
	))
	push!(subplots, p_info)

	plot(subplots...; layout=(2, 4), size=(1180, 620), plot_title="Experimento 1: Convergencia vs. Divergencia en [-1, 1] (2001 pts)")
end

# ╔═╡ c823d9e4-502b-4af3-9c42-334455667703
begin
	# Estimación por mínimos cuadrados de gamma(c) = exp(alpha(c)) en nodos equiespaciados (BigFloat)
	u_equi(s::Complex) = -one(real(s)) + real((s + 1) * log(s + 1) - (s - 1) * log(s - 1)) / 2

	cs_gamma = [0.20, 0.30, 0.40, 0.45, 0.48, 0.50, 0.51, 0.52, 0.525, 0.53, 0.54, 0.56, 0.60, 0.75, 1.00]
	ns_fit_40_60 = collect(40:2:60)
	ns_fit_asymp = collect(120:20:220)

	gamma_results = let
		x_eval_bf = collect(range(BigFloat(-1), BigFloat(1), length=1001))
		# Para n grande, combinamos la malla con puntos medios de los subintervalos externos
		gammas_40_60 = Float64[]
		gammas_asymp = Float64[]

		# Precomputar matrices para n = 40:2:60
		mats_1 = [begin
			xn = nodos_equiespaciados(n; T=BigFloat)
			wn = pesos_baricentricos(xn)
			(xn, matriz_baricentrica(xn, wn, x_eval_bf)...)
		end for n in ns_fit_40_60]

		# Para n = 120:20:220 usamos malla densificada cerca de los extremos + interior
		mats_2 = [begin
			xn = nodos_equiespaciados(n; T=BigFloat)
			wn = pesos_baricentricos(xn)
			mids_ext = [xn[k] + (xn[k+1] - xn[k]) / 2 for k in (n - 10):n]
			xe = vcat(collect(range(BigFloat(0), BigFloat(1), length=301)), mids_ext)
			(xn, xe, matriz_baricentrica(xn, wn, xe)...)
		end for n in ns_fit_asymp]

		for c in cs_gamma
			c_bf = BigFloat(c)
			f_ex_1 = f_runge.(x_eval_bf, c_bf)
			errs_1 = Float64[]
			for (xn, K, den, hit) in mats_1
				p = evaluar_con_matriz(K, den, hit, f_runge.(xn, c_bf))
				push!(errs_1, Float64(maximum(abs.(f_ex_1 .- p))))
			end
			α1, _ = hcat(ns_fit_40_60, ones(length(ns_fit_40_60))) \ log.(errs_1)
			push!(gammas_40_60, exp(α1))

			errs_2 = Float64[]
			for (xn, xe, K, den, hit) in mats_2
				p = evaluar_con_matriz(K, den, hit, f_runge.(xn, c_bf))
				f_ex_2 = f_runge.(xe, c_bf)
				push!(errs_2, Float64(maximum(abs.(f_ex_2 .- p))))
			end
			α2, _ = hcat(ns_fit_asymp, ones(length(ns_fit_asymp))) \ log.(errs_2)
			push!(gammas_asymp, exp(α2))
		end

		target_pot = -1 + log(2.0)
		gammas_teor = [exp(target_pot - u_equi(im * c)) for c in cs_gamma]

		# Búsqueda numérica de c* donde gamma(c*) = 1 por interpolación lineal en la vecindad del cruce
		function encontrar_cruce(cs, gs)
			for i in 1:(length(cs) - 1)
				if (gs[i] - 1.0) * (gs[i + 1] - 1.0) <= 0
					t = (1.0 - gs[i]) / (gs[i + 1] - gs[i])
					return cs[i] + t * (cs[i + 1] - cs[i])
				end
			end
			return NaN
		end

		c_star_40_60 = encontrar_cruce(cs_gamma, gammas_40_60)
		c_star_asymp = encontrar_cruce(cs_gamma, gammas_asymp)

		(g4060=gammas_40_60, gasymp=gammas_asymp, gteor=gammas_teor,
		 c_star_40_60=c_star_40_60, c_star_asymp=c_star_asymp)
	end
end

# ╔═╡ d934eaf5-613c-4b04-ad53-445566778804
let
	p = plot(
		cs_gamma, gamma_results.gteor;
		lw=2.5, color=:black, ls=:dash,
		label="Teórica potencial: exp(u_crit - u(ic))",
		xlabel="Parámetro c", ylabel="Tasa geométrica γ(c) = exp(α(c))",
		title="Localización numérica del umbral crítico c* (nodos equiespaciados, BigFloat)",
		legend=:topright, minorgrid=true
	)
	plot!(p, cs_gamma, gamma_results.gasymp; lw=2.2, marker=:circle, ms=4, color=:royalblue,
		label=@sprintf("Ajuste BigFloat n∈[120,220] (c*≈%.4f)", gamma_results.c_star_asymp))
	plot!(p, cs_gamma, gamma_results.g4060; lw=2.0, marker=:square, ms=4, color=:crimson,
		label=@sprintf("Ajuste BigFloat n∈[40,60] (c*≈%.4f)", gamma_results.c_star_40_60))
	hline!(p, [1.0]; lw=1.4, ls=:dot, color=:gray40, label="Umbral γ = 1")
	vline!(p, [0.52552491457]; lw=1.4, ls=:dashdot, color=:forestgreen, label="c* teórico ≈ 0.5255")
	p
end

# ╔═╡ e045fb06-724d-4c15-be64-556677889905
let
	filas = join([
		@sprintf("| %.3f | %.5f | %.5f | %.5f |", cs_gamma[i], gamma_results.g4060[i], gamma_results.gasymp[i], gamma_results.gteor[i])
		for i in eachindex(cs_gamma)
	], "\n")
	Markdown.parse("""
	**Interpretación de las tasas estimadas `γ(c) = exp(α(c))` en nodos equiespaciados (`BigFloat`):**

	En la tabla se comparan las tasas obtenidas por regresión lineal de `log(Eₙ)` en dos rangos de grado (`n ∈ [40, 60]` sobre malla de 1001 puntos, y `n ∈ [120, 220]` reforzada con los puntos medios de los subintervalos externos donde se localizan los picos de Runge) frente a la tasa límite exacta de la teoría de potencial `γ_teor(c) = exp(u_crit - u_equi(i·c))`:

	| `c` | `γ(c)` (`n ∈ [40,60]`) | `γ(c)` (`n ∈ [120,220]`) | `γ_teor(c)` |
	|---:|---:|---:|---:|
	$filas

	**¿Por qué el cruce finito está ligeramente a la izquierda de `0.5255`?**
	* El error equiespaciado obedece una ley asintótica de la forma `Eₙ ~ C · n^(-κ) · γ_teor(c)^n`, con un factor algebraico preasintótico `n^(-κ)` que decrece lentamente con `n`. Al ajustar únicamente una recta `α·n + β`, ese término aporta una pendiente negativa adicional `~ -κ/n̄`, desplazando la tasa aparente ligeramente hacia abajo.
	* Por ello, en la ventana `n ∈ [40, 60]` el cruce `γ = 1` ocurre en `c*_(40:60) ≈ $(round(gamma_results.c_star_40_60, digits=5))`, mientras que al avanzar hacia grados altos `n ∈ [120, 220]` (ya posible gracias a los 512 bits de `BigFloat`), el cruce sube a `c*_(120:220) ≈ $(round(gamma_results.c_star_asymp, digits=5))`, acercándose progresivamente al límite teórico `c* ≈ 0.525525`.
	* Nótese además que en las gráficas de convergencia de Exp. 1, para `c = 0.60` y `c = 1.0`, los nodos equiespaciados en `BigFloat` convergen de forma limpia, mientras que en `Float64` la curva se quiebra hacia arriba cerca de `n ≈ 40–50` debido exclusivamente al redondeo `O(2ⁿ)`.
	""")
end

# ╔═╡ 3012684b-e46c-4eb9-bbf0-758610562066
md"""
### 3.1 Verificación numérica de la Región de Runge en $\mathbb{C}$
El potencial continuo límite de los nodos equiespaciados en $[-1, 1]$ es:
$$u(s) = -1 + \frac{1}{2}\operatorname{Re}\big[(s+1)\log(s+1) - (s-1)\log(s-1)\big].$$
Para determinar el umbral teórico $c^*$ directamente desde el potencial logarítmico sin asumirlo de antemano:
1. Evaluamos $u(x + i y)$ en una malla bidimensional sobre $[-1.5, 1.5] \times [-0.8, 0.8]$ para trazar la familia de curvas equipotenciales y destacar en rojo el nivel crítico $u(s) = -1 + \log 2$ (la **región de Runge** que pasa por $\pm 1$).
2. Resolvemos $u(0 + i y^*) = -1 + \log 2$ mediante **250 pasos de bisección** en el intervalo inicial $[0.4, 0.7]$ usando aritmética `BigFloat` de 512 bits, obteniendo el cruce exacto sobre el eje imaginario.
"""

# ╔═╡ 78a5645f-326e-4611-9f14-92739e426bc6
begin
	# Resolución de u_equi(0 + im*y) == -1 + log(2) mediante bisección en BigFloat (256 bits)
	y_star_bf = let
		target = -one(BigFloat) + log(BigFloat(2))
		lo, hi = BigFloat("0.4"), BigFloat("0.7")
		for _ in 1:250
			mid = (lo + hi) / 2
			val = u_equi(Complex{BigFloat}(0, mid))
			if val < target
				lo = mid
			else
				hi = mid
			end
		end
		(lo + hi) / 2
	end
	y_star_f64 = Float64(y_star_bf)
end

# ╔═╡ f1560c17-835e-4d26-cf75-66778899aa06
let
	xs = range(-1.5, 1.5, length=320)
	ys = range(-0.8, 0.8, length=240)
	Z = [u_equi(x + im * y) for y in ys, x in xs]
	u_crit = -1 + log(2.0)

	p = contour(
		xs, ys, Z;
		levels=range(-1.0, 0.2, length=16),
		color=:steelblue, lw=0.8, alpha=0.55,
		aspect_ratio=:equal,
		xlims=(-1.5, 1.5), ylims=(-0.8, 0.8),
		xlabel="Re(s)", ylabel="Im(s)",
		title="Región de Runge: contorno u(s) = -1 + log(2)"
	)
	contour!(p, xs, ys, Z; levels=[u_crit], color=:crimson, lw=3.0, colorbar=false)
	plot!(p, [-1.0, 1.0], [0.0, 0.0]; lw=3.5, color=:black, label="Intervalo [-1, 1]")
	scatter!(p, [0.0, 0.0], [y_star_f64, -y_star_f64];
		ms=6, color=:crimson, markerstrokecolor=:white,
		label=@sprintf("Cruces ±i·y* (y* ≈ %.7f)", y_star_f64))
	p
end

# ╔═╡ 02671d28-946f-4e37-d086-778899aabb07
let
	s_y = string(y_star_bf)[1:min(end, 36)]
	Markdown.parse("""
	**Verificación en `ℂ` y significado geométrico:**  
	Resolviendo `u_equi(i·y*) = -1 + log(2)` por bisección con 512 bits de precisión (`BigFloat`) se obtiene:
	\$\$y^* = $(s_y)\\dots\$\$
	Este resultado coincide cifra por cifra con el valor teórico \$y^* \\approx 0.52552491457\$ (Trefethen, Cap. 13). En la gráfica superior, la curva roja cerrada encierra los puntos complejos donde \$u(s) < -1 + \\log 2\$:
	* Si los polos \$\\pm i c\$ de \$f_c\$ caen **dentro** de esta región (\$0 < c < y^*\$), la diferencia de potencial \$u(\\pm 1) - u(i c) > 0\$ hace que el error crezca exponencialmente cerca de los extremos \$\\pm 1\$.
	* Si \$c > y^*\$, los polos quedan **fuera** de la región de Runge, por lo que \$f_c\$ es analítica en todo su interior y la interpolación equiespaciada converge exponencialmente en aritmética exacta.
	""")
end

# ╔═╡ 21418261-f1c9-4f2b-bd76-891a40f6b132
md"""
## 4. Experimento 2: Análisis de la Cota del Teorema 2 (Kincaid §6.1)

Según el Teorema 2 de Kincaid, el error depende de dos factores multiplicativos:
$$|f_c(x) - p_n(x)| \le \frac{\max_{t \in [-1,1]} |f_c^{(n+1)}(t)|}{(n+1)!} \cdot \max_{x \in [-1,1]} \prod_{i=0}^{n} |x - x_i|.$$

**Qué se implementa y evalúa en las dos celdas siguientes:**
1. **Factor geométrico (polinomio nodal):** Para $n = 4:2:60$, calculamos $\max_{x \in [-1,1]} |\omega_{n+1}(x)| = \max_{x \in [-1,1]} \prod_{i=0}^n |x - x_i|$ sobre 2001 puntos en los cuatro tipos de nodos, y lo comparamos en escala `semilogy` contra la cota mínima $2^{-n}$ demostrada en el Teorema 5 para las raíces de Chebyshev.
2. **Factor analítico (derivada de orden $n+1$ vía integral de Cauchy):** Dado que derivar simbólicamente hasta orden $n+1 = 61$ es costoso e inestable por cancelación en `Float64`, utilizamos la **fórmula integral de Cauchy** en `BigFloat`:
   $$\frac{f_c^{(n+1)}(t)}{(n+1)!} = \frac{1}{2\pi i} \oint_{|z - t| = r(t)} \frac{f_c(z)}{(z - t)^{n+2}}\,dz = \frac{1}{2\pi\,r(t)^{n+1}} \int_0^{2\pi} f_c\!\left(t + r(t)e^{i\theta}\right) e^{-i(n+1)\theta}\,d\theta.$$
   Para cualquier $c > 0$ (incluso $c < 1$), las singularidades $\pm i c$ distan $\sqrt{t^2 + c^2}$ del punto $t \in [-1, 1]$; por ello elegimos en cada $t$ una circunferencia centrada en $t$ de radio $r(t) = 0.75\sqrt{t^2 + c^2}$, garantizando que rodee a $t$ sin encerrar a $\pm i c$, y evaluamos la integral periódica con la regla del trapecio en $M = 256$ puntos. Finalmente multiplicamos este máximo por $\max |\omega_{n+1}|$ para contrastar la **cota del Teorema 2** contra el **error real $E_n$** en $c = 0.4$ y $c = 0.6$.
"""

# ╔═╡ 1752c389-6f18-455a-870d-78f67e3a16fb
let
	# 1. Máximo del polinomio nodal |ω_{n+1}(x)| = ∏ |x - x_i| en [-1, 1] para n = 4:2:60
	ns_nodal = collect(4:2:60)
	x_eval = collect(range(-1.0, 1.0, length=2001))

	function max_omega(nodes, x_grid)
		m = 0.0
		@inbounds for x in x_grid
			p = 1.0
			for xi in nodes
				p *= abs(x - xi)
			end
			if p > m
				m = p
			end
		end
		return m
	end

	w_eq  = [max_omega(nodos_equiespaciados(n), x_eval) for n in ns_nodal]
	w_cr  = [max_omega(nodos_chebyshev_raices(n), x_eval) for n in ns_nodal]
	w_ce  = [max_omega(nodos_chebyshev_extremos(n), x_eval) for n in ns_nodal]
	w_leg = [max_omega(nodos_legendre(n), x_eval) for n in ns_nodal]
	cheb_teor = 2.0 .^ (-ns_nodal)

	p1 = plot(ns_nodal, w_eq; yscale=:log10, lw=2.3, color=:crimson, label="Equiespaciados",
		xlabel="Grado n", ylabel="max |ωₙ₊₁(x)| en [-1, 1]",
		title="Polinomio nodal máximo vs. 2⁻ⁿ", legend=:bottomleft, minorgrid=true)
	plot!(p1, ns_nodal, w_cr;  lw=2.0, color=:royalblue, label="Chebyshev raíces")
	plot!(p1, ns_nodal, w_ce;  lw=1.8, ls=:dot, color=:teal, label="Chebyshev extremos")
	plot!(p1, ns_nodal, w_leg; lw=1.8, ls=:dashdot, color=:purple, label="Legendre")
	plot!(p1, ns_nodal, cheb_teor; lw=1.6, ls=:dash, color=:black, label="Teórico 2⁻ⁿ (Teo. 5)")
	p1
end

# ╔═╡ 13782e39-a570-4f48-e197-8899aabbcc08
let
	# 2. Estimación numérica de max |f_c^{(n+1)}| / (n+1)! vía integral de Cauchy en BigFloat
	#    y comparación de la cota del Teorema 2 frente al error real E_n.
	#    Para evitar los polos ±ic (con c < 1), para cada t ∈ [-1, 1] integramos sobre una
	#    circunferencia centrada en t de radio r(t) = 0.75 * sqrt(t^2 + c^2) que no encierra ±ic.
	function estimar_derivada_cauchy(c_val, n::Int; M::Int=256)
		c_bf = BigFloat(c_val)
		ts = range(BigFloat(0), BigFloat(1), length=101)
		thetas = [2 * BigFloat(π) * k / M for k in 0:(M - 1)]
		exps = [exp(-im * (n + 1) * th) for th in thetas]
		zs_u = [exp(im * th) for th in thetas]
		max_val = BigFloat(0)
		for t in ts
			r = BigFloat("0.75") * sqrt(t^2 + c_bf^2)
			s = zero(Complex{BigFloat})
			for k in 1:M
				s += f_runge(t + r * zs_u[k], c_bf) * exps[k]
			end
			val = abs(s) / (M * r^(n + 1))
			if val > max_val
				max_val = val
			end
		end
		return Float64(max_val)
	end

	function max_omega_grid(nodes, x_grid)
		m = 0.0
		@inbounds for x in x_grid
			p = 1.0
			for xi in nodes
				p *= abs(x - xi)
			end
			m = max(m, p)
		end
		return m
	end

	ns_cota = collect(4:4:60)
	x_grid = collect(range(-1.0, 1.0, length=2001))
	plots_cota = Plots.Plot[]

	for c_val in [0.4, 0.6]
		deriv_est = [estimar_derivada_cauchy(c_val, n) for n in ns_cota]
		w_eq = [max_omega_grid(nodos_equiespaciados(n), x_grid) for n in ns_cota]
		w_cr = [max_omega_grid(nodos_chebyshev_raices(n), x_grid) for n in ns_cota]

		cota_eq = deriv_est .* w_eq
		cota_cr = deriv_est .* w_cr

		# Error real (reutilizando indices pares de exp1_data)
		idx_map = [findfirst(==(n), ns_exp1) for n in ns_cota]
		real_eq = [exp1_data.eq_bf[c_val][idx] for idx in idx_map]
		real_cr = [exp1_data.cr[c_val][idx] for idx in idx_map]

		plt = plot(ns_cota, deriv_est; yscale=:log10, lw=2.0, ls=:dot, color=:gray35,
			label="max |f⁽ⁿ⁺¹⁾| / (n+1)! (Cauchy)",
			xlabel="Grado n", ylabel="Magnitud",
			title=@sprintf("Cota Teorema 2 vs Error real (c = %.1f)", c_val),
			legend=(c_val == 0.4 ? :topleft : :bottomleft), minorgrid=true)
		plot!(plt, ns_cota, cota_eq; lw=2.0, ls=:dash, color=:crimson, label="Cota Teo. 2 (Equi)")
		plot!(plt, ns_cota, real_eq; lw=2.4, color=:crimson, label="Error real Eₙ (Equi)")
		plot!(plt, ns_cota, cota_cr; lw=2.0, ls=:dash, color=:royalblue, label="Cota Teo. 2 (Cheb)")
		plot!(plt, ns_cota, real_cr; lw=2.4, color=:royalblue, label="Error real Eₙ (Cheb)")
		push!(plots_cota, plt)
	end

	plot(plots_cota...; layout=(1, 2), size=(1120, 440))
end

# ╔═╡ 24893f4a-b681-4059-f208-99aabbccddee
md"""
**Interpretación del Experimento 2:**  
* **Por qué fallan los nodos equiespaciados en $\omega_{n+1}$:** En la primera figura se observa que las raíces de Chebyshev alcanzan exactamente la envolvente óptima $2^{-n}$, y tanto los extremos de Chebyshev como Legendre permanecen a un factor constante pequeño de ella. En cambio, en nodos equiespaciados $\max|\omega_{n+1}(x)|$ se alcanza en los subintervalos extremos cerca de $\pm 1$ y crece exponencialmente respecto a Chebyshev como $(4/e)^n$ (su magnitud decae solo como $\sim (2/e)^n$ frente a $2^{-n}$).
* **Por qué la cota global del Teorema 2 puede divergir aunque Chebyshev converja ($c = 0.4$ vs. $c = 0.6$):** En la segunda figura, el cociente $\max_{t\in[-1,1]} |f_c^{(n+1)}(t)|/(n+1)!$ estimado por Cauchy crece asintóticamente como $c^{-(n+1)}$, gobernado por la cercanía de $\pm i c$ al centro $t = 0$. Al multiplicarlo por $2^{-n}$ (Chebyshev), la cota del Teorema 2 se comporta como $(2c)^{-n}$:
  * Para $c = 0.6 > 0.5$, $(2c)^{-n} = 1.2^{-n} \to 0$, de modo que la cota garantiza convergencia (si bien es mucho más pesimista que el error real $\mathcal{O}(\rho^{-n})$ con $\rho \approx 1.766$).
  * Para $c = 0.4 < 0.5$, $(2c)^{-n} = 0.8^{-n} \to \infty$: **la cota del Teorema 2 diverge** incluso para Chebyshev, **aunque el error real converge exponencialmente** ($\rho \approx 1.477$). Esto evidencia que tomar por separado el máximo de la derivada (en $t \approx 0$) y el máximo del polinomio nodal (en $x \approx \pm 1$) ignora la dependencia real entre $\xi_x$ y $x$.
"""

# ╔═╡ 818928e1-babb-46bf-8bfe-8044be3102a9
md"""
## 5. Experimentos de Kincaid: CP 6.2.1, CP 6.4.8 y Problema 6.1.36

En esta sección aplicamos las herramientas baricéntricas desarrolladas para reproducir y explicar tres casos clásicos de Kincaid & Cheney:

### 5.1 CP 6.2.1: $f(x) = \frac{1}{1+x^2}$ en $[-5, 5]$ ($n = 5, 10, 15$)
Mediante el cambio de variable $x = 5t$ ($t \in [-1, 1]$), interpolar $\frac{1}{1+x^2}$ en $[-5, 5]$ equivale exactamente a interpolar $f_c(t) = \frac{1}{1 + (t/0.2)^2}$ en $[-1, 1]$ con $c = 0.2 < c^* \approx 0.5255$. Construimos los interpolantes equiespaciados $p_5, p_{10}, p_{15}$, los graficamos junto con $f(x)$ y tabulamos el error $f(x) - p_n(x)$ en **30 puntos equiespaciados** de $[-5, 5]$. Observe cómo en el centro el error disminuye al aumentar $n$, mientras que en los bordes ($|x| \in [3.5, 5]$) aparecen oscilaciones cada vez más violentas.

### 5.2 CP 6.4.8: $f(x) = \frac{1}{1 + 6x^2}$ en $[-1, 1]$ ($n = 20$)
Aquí los polos están en $\pm i/\sqrt{6}$, es decir $c = 1/\sqrt{6} \approx 0.4082 < c^*$. Comparamos dos interpolantes de grado $n = 20$ ($21$ nodos): uno con nodos equiespaciados y otro con raíces de Chebyshev, evaluando ambos en **41 puntos equiespaciados** de $[-1, 1]$ (en gráficas `semilogy` y tabla punto a punto) y contrastando este comportamiento con el de los *splines cúbicos*.

### 5.3 Problema 6.1.36: ¿Se comportan igual $\frac{1}{1+x^2}$ y $e^{-x^2}$?
Ambas funciones tienen forma de campana suave y simétrica sobre $\mathbb{R}$, pero su estructura en el plano complejo $\mathbb{C}$ es radicalmente distinta:
* $f(z) = \frac{1}{1+z^2}$ tiene polos simples en $z = \pm i$ (que al reescalar $[-5, 5] \to [-1, 1]$ corresponden a $\pm 0.2i$, profundamente dentro de la región de Runge). Su divergencia es **matemática**.
* $g(z) = e^{-z^2}$ es una **función entera** (analítica en todo $\mathbb{C}$, sin singularidades), por lo que en **aritmética exacta** su interpolación polinomial en nodos equiespaciados converge sobre cualquier intervalo $[-a, a]$. Sin embargo, en `Float64`, el crecimiento $O(2^n)$ de los pesos baricéntricos $\binom{n}{j}$ amplifica los errores de redondeo hasta provocar una **divergencia numérica** para $n$ grande. Para evidenciar ambos efectos por separado, graficamos explícitamente $e^{-x^2}$ tanto en `Float64` como en `BigFloat` (512 bits) para $n = 4:2:60$.
"""

# ╔═╡ a2a98e80-6480-4c4a-a59c-7f6d1caf6ed7
begin
	# --- Kincaid CP 6.2.1 ---
	cp621_data = let
		f_k(x) = 1 / (1 + x^2)
		x_dense = collect(range(-5.0, 5.0, length=1001))
		x_30 = collect(range(-5.0, 5.0, length=30))
		ns_621 = [5, 10, 15]

		p_dense = Dict{Int, Vector{Float64}}()
		err_30  = Dict{Int, Vector{Float64}}()
		for n in ns_621
			xn = nodos_equiespaciados(n; T=Float64, a=-5, b=5)
			fn = f_k.(xn)
			wn = pesos_baricentricos(xn)
			p_dense[n] = evaluar_baricentrica(xn, fn, wn, x_dense)
			err_30[n]  = f_k.(x_30) .- evaluar_baricentrica(xn, fn, wn, x_30)
		end
		(f_k=f_k, x_dense=x_dense, x_30=x_30, ns=ns_621, p_dense=p_dense, err_30=err_30)
	end

	p_621_a = plot(cp621_data.x_dense, cp621_data.f_k.(cp621_data.x_dense);
		lw=2.8, color=:black, label="f(x) = 1/(1+x²)",
		xlabel="x", ylabel="y", title="CP 6.2.1: Interpolantes en [-5, 5]",
		ylims=(-0.6, 2.2), minorgrid=true)
	plot!(p_621_a, cp621_data.x_dense, cp621_data.p_dense[5];  lw=1.8, ls=:dot,  color=:royalblue, label="p₅(x)")
	plot!(p_621_a, cp621_data.x_dense, cp621_data.p_dense[10]; lw=1.9, ls=:dash, color=:darkorange, label="p₁₀(x)")
	plot!(p_621_a, cp621_data.x_dense, cp621_data.p_dense[15]; lw=2.0, color=:crimson, label="p₁₅(x)")

	p_621_b = plot(cp621_data.x_30, cp621_data.err_30[5];  lw=1.8, marker=:circle, ms=3, color=:royalblue,
		label="f - p₅", xlabel="x (30 pts)", ylabel="f(x) - pₙ(x)",
		title="CP 6.2.1: Error en 30 puntos equiespaciados", minorgrid=true)
	plot!(p_621_b, cp621_data.x_30, cp621_data.err_30[10]; lw=1.8, marker=:square, ms=3, color=:darkorange, label="f - p₁₀")
	plot!(p_621_b, cp621_data.x_30, cp621_data.err_30[15]; lw=2.0, marker=:diamond, ms=3, color=:crimson, label="f - p₁₅")

	plot(p_621_a, p_621_b; layout=(1, 2), size=(1120, 420))
end

# ╔═╡ 359a405b-c792-416a-8319-aabbccddeeff
let
	filas = join([
		@sprintf("| %2d | %8.4f | %10.6f | %12.4e | %12.4e | %12.4e |",
			i, cp621_data.x_30[i], cp621_data.f_k(cp621_data.x_30[i]),
			cp621_data.err_30[5][i], cp621_data.err_30[10][i], cp621_data.err_30[15][i])
		for i in eachindex(cp621_data.x_30)
	], "\n")
	Markdown.parse("""
	**Tabla CP 6.2.1 — Error `f(x) - pₙ(x)` en 30 puntos equiespaciados de `[-5, 5]`:**

	| # | `x` | `f(x)` | `f(x) - p₅(x)` | `f(x) - p₁₀(x)` | `f(x) - p₁₅(x)` |
	|---:|---:|---:|---:|---:|---:|
	$filas
	""")
end

# ╔═╡ 460b516c-d8a3-427b-942a-bbccddeeff00
begin
	# --- Kincaid CP 6.4.8 ---
	cp648_data = let
		f_648(x) = 1 / (1 + 6 * x^2)
		n = 20
		x_dense = collect(range(-1.0, 1.0, length=1001))
		x_41 = collect(range(-1.0, 1.0, length=41))

		xn_eq = nodos_equiespaciados(n; T=Float64)
		wn_eq = pesos_baricentricos(xn_eq)
		xn_ch = nodos_chebyshev_raices(n; T=Float64)
		wn_ch = pesos_baricentricos(xn_ch)

		p_eq_dense = evaluar_baricentrica(xn_eq, f_648.(xn_eq), wn_eq, x_dense)
		p_ch_dense = evaluar_baricentrica(xn_ch, f_648.(xn_ch), wn_ch, x_dense)

		f_41    = f_648.(x_41)
		p_eq_41 = evaluar_baricentrica(xn_eq, f_648.(xn_eq), wn_eq, x_41)
		p_ch_41 = evaluar_baricentrica(xn_ch, f_648.(xn_ch), wn_ch, x_41)

		err_eq_41 = f_41 .- p_eq_41
		err_ch_41 = f_41 .- p_ch_41

		(f_648=f_648, x_dense=x_dense, x_41=x_41, f_41=f_41,
		 p_eq_dense=p_eq_dense, p_ch_dense=p_ch_dense,
		 p_eq_41=p_eq_41, p_ch_41=p_ch_41,
		 err_eq_41=err_eq_41, err_ch_41=err_ch_41)
	end

	p_648_a = plot(cp648_data.x_dense, cp648_data.f_648.(cp648_data.x_dense);
		lw=2.8, color=:black, label="f(x) = 1/(1+6x²)",
		xlabel="x", ylabel="y", title="CP 6.4.8 (n = 20): Equiespaciados vs Chebyshev",
		ylims=(-0.4, 1.6), minorgrid=true)
	plot!(p_648_a, cp648_data.x_dense, cp648_data.p_eq_dense; lw=2.0, color=:crimson, label="p₂₀ Equiespaciados")
	plot!(p_648_a, cp648_data.x_dense, cp648_data.p_ch_dense; lw=2.0, ls=:dash, color=:royalblue, label="p₂₀ Chebyshev")

	p_648_b = plot(cp648_data.x_41, max.(abs.(cp648_data.err_eq_41), 1e-16);
		yscale=:log10, lw=2.0, marker=:circle, ms=3, color=:crimson,
		label="|f - p₂₀| Equiespaciados", xlabel="x (41 pts)", ylabel="|f(x) - p₂₀(x)|",
		title="CP 6.4.8: Error absoluto en 41 puntos", minorgrid=true)
	plot!(p_648_b, cp648_data.x_41, max.(abs.(cp648_data.err_ch_41), 1e-16);
		lw=2.0, marker=:square, ms=3, color=:royalblue, label="|f - p₂₀| Chebyshev")

	plot(p_648_a, p_648_b; layout=(1, 2), size=(1120, 420))
end

# ╔═╡ 571c627d-e9b4-438c-a53b-ccddeeff0011
let
	filas = join([
		@sprintf("| %2d | %6.2f | %9.6f | %10.6f | %11.3e | %10.6f | %11.3e |",
			i, cp648_data.x_41[i], cp648_data.f_41[i],
			cp648_data.p_eq_41[i], cp648_data.err_eq_41[i],
			cp648_data.p_ch_41[i], cp648_data.err_ch_41[i])
		for i in eachindex(cp648_data.x_41)
	], "\n")
	max_eq = maximum(abs, cp648_data.err_eq_41)
	max_ch = maximum(abs, cp648_data.err_ch_41)
	Markdown.parse("""
	**Análisis comparativo CP 6.4.8 (`f(x) = 1/(1+6x²)`, `n = 20`, 41 puntos equiespaciados):**
	* **Error máximo medido en los 41 puntos:** **Equiespaciados = `$(@sprintf("%.4e", max_eq))`** vs. **Chebyshev = `$(@sprintf("%.4e", max_ch))`**, lo que representa una reducción del error de más de **$(round(Int, max_eq / max_ch))×** usando exactamente el mismo grado polinomial (`n = 20`).
	* **Distribución espacial del error:** En nodos equiespaciados, el error es pequeño cerca del origen pero crece varios órdenes de magnitud hacia los extremos `x ≈ ±1`; en nodos de Chebyshev, las oscilaciones quedan repartidas uniformemente (*equioscilación*) con amplitud minúscula en todo `[-1, 1]`.

	| # | `x` | `f(x)` | `p₂₀ equi(x)` | Error equi | `p₂₀ Cheb(x)` | Error Cheb |
	|---:|---:|---:|---:|---:|---:|---:|
	$filas

	**¿Por qué los *splines cúbicos* evitan estas oscilaciones?**  
	Un spline cúbico interpolante no eleva el grado polinomial globalmente (`n → ∞`), sino que ajusta polinomios de **grado fijo 3 por subintervalos** acoplados con continuidad `C²` (valores, primera y segunda derivadas continuas en los nodos). De este modo:
	1. Cada tramo tiene soporte local y su error queda acotado por `O(h⁴ ||f⁽⁴⁾||_∞)` dependiendo únicamente de la regularidad real de `f` en `[a, b]`.
	2. Al no crecer el grado global ni existir acoplamiento exponencial por pesos de alto orden, el spline es completamente inmune a las singularidades complejas de `1/(1+6x²)` fuera del intervalo real y no sufre el fenómeno de Runge.
	""")
end

# ╔═╡ 682d738e-fac5-449d-b64c-ddeeff001122
begin
	# --- Kincaid Problema 6.1.36: 1/(1+x^2) vs exp(-x^2) en [-5, 5] con nodos equiespaciados ---
	prob6136_data = let
		ns_p = collect(4:2:60)
		x_eval_64 = collect(range(-5.0, 5.0, length=2001))
		x_eval_bf = collect(range(BigFloat(-5), BigFloat(5), length=2001))

		f_rat(x) = 1 / (1 + x^2)
		g_ent(x) = exp(-x^2)

		f_ex_64 = f_rat.(x_eval_64)
		g_ex_64 = g_ent.(x_eval_64)
		f_ex_bf = f_rat.(x_eval_bf)
		g_ex_bf = g_ent.(x_eval_bf)

		err_f_64 = Float64[]
		err_f_bf = Float64[]
		err_g_64 = Float64[]
		err_g_bf = Float64[]

		for n in ns_p
			xn64 = nodos_equiespaciados(n; T=Float64, a=-5, b=5)
			wn64 = pesos_baricentricos(xn64)
			pf64 = evaluar_baricentrica(xn64, f_rat.(xn64), wn64, x_eval_64)
			pg64 = evaluar_baricentrica(xn64, g_ent.(xn64), wn64, x_eval_64)
			push!(err_f_64, max(maximum(abs.(f_ex_64 .- pf64)), 1e-17))
			push!(err_g_64, max(maximum(abs.(g_ex_64 .- pg64)), 1e-17))

			xnbf = nodos_equiespaciados(n; T=BigFloat, a=-5, b=5)
			wnbf = pesos_baricentricos(xnbf)
			Kbf, denbf, hitbf = matriz_baricentrica(xnbf, wnbf, x_eval_bf)
			pfbf = evaluar_con_matriz(Kbf, denbf, hitbf, f_rat.(xnbf))
			pgbf = evaluar_con_matriz(Kbf, denbf, hitbf, g_ent.(xnbf))
			push!(err_f_bf, max(Float64(maximum(abs.(f_ex_bf .- pfbf))), 1e-30))
			push!(err_g_bf, max(Float64(maximum(abs.(g_ex_bf .- pgbf))), 1e-30))
		end
		(ns=ns_p, f64=err_f_64, fbf=err_f_bf, g64=err_g_64, gbf=err_g_bf)
	end

	plot(prob6136_data.ns, prob6136_data.fbf; yscale=:log10, lw=2.4, color=:crimson,
		label="1/(1+x²) — BigFloat (divergencia teórica)",
		xlabel="Grado n", ylabel="max |f(x) - pₙ(x)| en [-5, 5]",
		title="Problema 6.1.36: Polos complejos vs. función entera (nodos equiespaciados)",
		legend=:bottomleft, ylims=(1e-6, 1e10), minorgrid=true)
	plot!(prob6136_data.ns, prob6136_data.f64; lw=1.8, ls=:dash, color=:darkorange,
		label="1/(1+x²) — Float64")
	plot!(prob6136_data.ns, prob6136_data.g64; lw=2.3, color=:purple,
		label="exp(-x²) — Float64 (redondeo O(2ⁿ) diverge desde n≈52)")
	plot!(prob6136_data.ns, prob6136_data.gbf; lw=2.5, color=:royalblue,
		label="exp(-x²) — BigFloat (convergencia de función entera)")
end

# ╔═╡ 793e849f-0bd6-45ae-c75d-eeff00112233
let
	s_fbf = @sprintf("%.3e", prob6136_data.fbf[end])
	s_gbf = @sprintf("%.3e", prob6136_data.gbf[end])
	s_g64_min = @sprintf("%.3e", minimum(prob6136_data.g64))
	s_g64_end = @sprintf("%.3e", prob6136_data.g64[end])
	Markdown.parse("""
	**Lectura de resultados del Problema 6.1.36 (en `[-5, 5]`, hasta `n = 60`):**
	* **`1/(1+x²)` (curvas roja y naranja):** tanto en `BigFloat` como en `Float64`, el error equiespaciado crece exponencialmente hasta `$s_fbf` en `n = 60`. Como el aumento de precisión a 512 bits no corrige la divergencia, queda demostrado que se trata de una **divergencia matemática intrínseca** causada por los polos en `±i`.
	* **`exp(-x²)` en `BigFloat` (curva azul):** tras un crecimiento transitorio inicial para grados bajos (`n ≤ 20`), la interpolación equiespaciada entra en convergencia rápida y cae hasta `$s_gbf` en `n = 60`, confirmando que una **función entera** converge en cualquier intervalo finito en aritmética exacta.
	* **`exp(-x²)` en `Float64` (curva morada):** inicialmente coincide punto a punto con `BigFloat` y desciende hasta un mínimo de `$s_g64_min` alrededor de `n ≈ 50`; a partir de ahí la amplificación `O(2ⁿ)` de los errores de redondeo domina sobre el error de aproximación y hace rebotar el error hasta `$s_g64_end` en `n = 60`.
	""")
end

# ╔═╡ fc8b35cd-ac79-452d-874d-0d95a942510c
md"""
## 6. Síntesis y Conclusiones

Los experimentos numéricos realizados con aritmética extendida (`BigFloat`, 512 bits) y doble precisión (`Float64`) confirman de manera coherente la teoría clásica y la teoría de potencial:

1. **Umbral crítico $c^*$:** Para $f_c(x) = (1 + (x/c)^2)^{-1}$ interpolada en nodos equiespaciados sobre $[-1, 1]$, la frontera que separa la divergencia exponencial ($c < c^*$) de la convergencia teórica ($c > c^*$) está determinada por la intersección de la equipotencial $u_{\text{equi}}(s) = -1 + \log 2$ con el eje imaginario en $y^* = 0.525524914575\dots$ Las regresiones empíricas de $\log E_n$ en `BigFloat` se aproximan a este valor a medida que $n$ crece y disminuye el sesgo preasintótico $O(n^{-1})$.
2. **Analiticidad real vs. analiticidad compleja:** Ser $C^\infty[-1, 1]$ no garantiza la convergencia de la interpolación equiespaciada; se requiere que la función sea analítica en toda la región de Runge (como se verificó contrastando $1/(1+x^2)$ frente a $e^{-x^2}$ en el Problema 6.1.36).
3. **Superioridad de nodos agrupados en los extremos:** Los nodos de Chebyshev (raíces y extremos) y Gauss-Legendre distribuyen su densidad límite según la medida de equilibrio $\frac{1}{\pi\sqrt{1-\tau^2}}$, minimizando $|\omega_{n+1}(x)|$ cerca de $\pm 1$, manteniendo constante la estabilidad numérica ($\Lambda_n$ sublineal) y logrando convergencia geométrica $\mathcal{O}(\rho^{-n})$ con $\rho = c + \sqrt{c^2+1}$ para todo $c > 0$.
4. **Doble barrera en nodos equiespaciados:** Incluso cuando $f$ converge teóricamente en nodos equiespaciados ($c > c^*$ o funciones enteras como $e^{-x^2}$), en aritmética `Float64` el crecimiento $O(2^n)$ de los pesos $\binom{n}{j}$ termina destruyendo la convergencia alrededor de $n \approx 40\text{–}50$. Solo mediante aritmética extendida (`BigFloat`) se observa la convergencia teórica limpia; en la práctica de precisión estándar, deben preferirse nodos de Chebyshev/Legendre o interpolación segmentaria (*splines cúbicos*).
"""

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
FastGaussQuadrature = "442a2c76-b920-505d-bb47-c5924d526838"
LinearAlgebra = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
Plots = "91a5bcdd-55d7-5caf-9e0b-520d859cae80"
Printf = "de0858da-6303-5e67-8744-51eddeeeb8d7"
Statistics = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"

[compat]
FastGaussQuadrature = "~1.3.0"
Plots = "~1.41.10"
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.11.9"
manifest_format = "2.0"
project_hash = "5c93e66ae34efb87d46a30e6e61fea18cd824b87"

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
deps = ["Artifacts", "LazyJLLWrappers", "Libdl"]
git-tree-sha1 = "4d0b66ab0ba8ed6fccfd82631775b22fc1f6823a"
uuid = "6e34b625-4abd-537c-b88f-471c36dfa7a0"
version = "1.0.10"

[[deps.Cairo_jll]]
deps = ["Artifacts", "Bzip2_jll", "CompilerSupportLibraries_jll", "Fontconfig_jll", "FreeType2_jll", "Glib_jll", "JLLWrappers", "Libdl", "Pixman_jll", "Xorg_libXext_jll", "Xorg_libXrender_jll", "Zlib_jll", "libpng_jll"]
git-tree-sha1 = "0cfb779e24fdced77a05df1dbe99200821a9f563"
uuid = "83423d85-b0ee-5818-9007-b63ccbeb887a"
version = "1.18.8+1"

[[deps.ColorSchemes]]
deps = ["ColorTypes", "ColorVectorSpace", "Colors", "FixedPointNumbers", "PrecompileTools", "Random"]
git-tree-sha1 = "060adaf7a5c2e14bca025edf0eea0206ffdebd87"
uuid = "35d6a980-a343-548e-a6ea-1d62b119f2f4"
version = "3.32.0"

[[deps.ColorTypes]]
deps = ["FixedPointNumbers", "Random"]
git-tree-sha1 = "af523e59de94de05b9b367a2ca4d63233aacd222"
uuid = "3da002f7-5984-5a60-b8a6-cbb66c0b333f"
version = "0.12.5"
weakdeps = ["StyledStrings"]

    [deps.ColorTypes.extensions]
    StyledStringsExt = "StyledStrings"

[[deps.ColorVectorSpace]]
deps = ["ColorTypes", "FixedPointNumbers", "LinearAlgebra", "Requires", "Statistics", "TensorCore"]
git-tree-sha1 = "1b26bfe1e23b0fbf350ef5e37a8608caeeafd9de"
uuid = "c3611d14-8923-5661-9e6a-0046d554d3a4"
version = "0.11.3"
weakdeps = ["SpecialFunctions"]

    [deps.ColorVectorSpace.extensions]
    SpecialFunctionsExt = "SpecialFunctions"

[[deps.Colors]]
deps = ["ColorTypes", "FixedPointNumbers", "LinearAlgebra", "Reexport"]
git-tree-sha1 = "0737a3e59f9d94957f5b177fa2ca40901636b85b"
uuid = "5ae59095-9a9b-59fe-a467-6f913c188581"
version = "0.13.4"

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
git-tree-sha1 = "50fc132ca085b05b7e09fe54447adc179c96df41"
uuid = "864edb3b-99cc-5e75-8d2d-829cb0a9cfe8"
version = "0.19.7"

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
git-tree-sha1 = "38ef52f18cbdfa783ec6c25acc23fb1e8525ec16"
uuid = "ffbed154-4ef7-542d-bbb7-c09d3a79fcae"
version = "0.10.2"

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
git-tree-sha1 = "30fbbf8fb9d4e5d3264b4eb10c04f8a9ebaf9381"
uuid = "2e619515-83b5-522b-bb60-26c02a35a201"
version = "2.11.0+0"

[[deps.FFMPEG]]
deps = ["FFMPEG_jll"]
git-tree-sha1 = "7bd13840b4148949e290748071bbe6826b3eabcd"
uuid = "c87230d0-a227-11e9-1b43-d7ebe4e7570a"
version = "0.4.6"

[[deps.FFMPEG_jll]]
deps = ["Artifacts", "Bzip2_jll", "FreeType2_jll", "FriBidi_jll", "JLLWrappers", "LAME_jll", "Libdl", "Ogg_jll", "OpenSSL_jll", "Opus_jll", "PCRE2_jll", "Zlib_jll", "libaom_jll", "libass_jll", "libfdk_aac_jll", "libva_jll", "libvorbis_jll", "x264_jll", "x265_jll"]
git-tree-sha1 = "0e882760626767d5406472c645751551a8bb34fd"
uuid = "b22a6f82-2f65-5046-a5b2-351ab43fb4e5"
version = "9.1.0+0"

[[deps.FastGaussQuadrature]]
deps = ["LinearAlgebra", "SpecialFunctions", "StaticArrays"]
git-tree-sha1 = "4916117dd032ec5959b7633aedbbac408ca5ddeb"
uuid = "442a2c76-b920-505d-bb47-c5924d526838"
version = "1.3.0"

[[deps.FileWatching]]
uuid = "7b1f6079-737a-58dc-b8bc-7a2ca5c1b5ee"
version = "1.11.0"

[[deps.FixedPointNumbers]]
deps = ["Random"]
git-tree-sha1 = "f17c93b5811e7f861842a2c15efbf67b631d3b4b"
uuid = "53c48c17-4a7d-5ca2-90c5-79b7896eea93"
version = "0.9.4"
weakdeps = ["Statistics"]

    [deps.FixedPointNumbers.extensions]
    FixedPointNumbersStatisticsExt = "Statistics"

[[deps.Fontconfig_jll]]
deps = ["Artifacts", "Bzip2_jll", "Expat_jll", "FreeType2_jll", "JLLWrappers", "Libdl", "Libuuid_jll", "Zlib_jll"]
git-tree-sha1 = "8de1957ed91ce3a9b03882a5759c151929a9aa06"
uuid = "a3f928ae-7b40-5064-980b-68af3947d34b"
version = "2.18.4+0"

[[deps.Format]]
git-tree-sha1 = "9c68794ef81b08086aeb32eeaf33531668d5f5fc"
uuid = "1fa38f19-a742-5d3f-a2b9-30dd87b9d5f8"
version = "1.3.7"

[[deps.FreeType2_jll]]
deps = ["Artifacts", "Bzip2_jll", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "d95a7a3a7e0f2fffc6291bd33035830aab01310b"
uuid = "d7e528f0-a631-5988-bf34-fe36492bcfd7"
version = "2.15.0+0"

[[deps.FriBidi_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e894be022a2eba58463939f1bf1f7f7006f27f52"
uuid = "559328eb-81f9-559d-9380-de523a88c83c"
version = "1.0.19+0"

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
deps = ["Artifacts", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "73190d819f1186be47cf524e91799468d2c24fa1"
uuid = "61579ee1-b43e-5ca0-a5da-69d92c66a64b"
version = "10.8.0+0"

[[deps.Glib_jll]]
deps = ["Artifacts", "GettextRuntime_jll", "JLLWrappers", "Libdl", "Libffi_jll", "Libiconv_jll", "Libmount_jll", "PCRE2_jll", "Zlib_jll"]
git-tree-sha1 = "1638fea231fe18a947dcbf007ce4975ffd2ef3aa"
uuid = "7746bdde-850d-59dc-9ae8-88ece973131d"
version = "2.90.2+0"

[[deps.Graphite2_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "69ffb934a5c5b7e086a0b4fee3427db2556fba6e"
uuid = "3b182d85-2403-5c21-9c21-1e1f0cc25472"
version = "1.3.16+0"

[[deps.HarfBuzz_jll]]
deps = ["Artifacts", "Cairo_jll", "Fontconfig_jll", "FreeType2_jll", "Glib_jll", "Graphite2_jll", "JLLWrappers", "Libdl", "Libffi_jll"]
git-tree-sha1 = "3373195b17beba7ccc1c82f00db9859e82f74c6b"
uuid = "2e76f6c2-a576-52d4-95c1-20adfe4de566"
version = "100.15002.0+0"

[[deps.InteractiveUtils]]
deps = ["Markdown"]
uuid = "b77e0a4c-d291-57a0-90e8-8db25a27a240"
version = "1.11.0"

[[deps.IrrationalConstants]]
git-tree-sha1 = "d22e8bdb3f03c300a103ff23c0dd5a654c6701de"
uuid = "92d709cd-6900-40b7-9082-c6be49f344b6"
version = "0.2.7"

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
git-tree-sha1 = "06d90f699285d055e34f0b014636a75a17ff2252"
uuid = "682c06a0-de6a-54ab-a142-c8b1cf79cde6"
version = "1.13.4"

    [deps.JSON.extensions]
    JSONArrowExt = ["ArrowTypes"]
    JSONSerializationExt = ["Serialization"]

    [deps.JSON.weakdeps]
    ArrowTypes = "31f734f8-188a-4ce0-8406-c8a06bd891cd"
    Serialization = "9e88b42a-f829-5b0c-bbe9-9e923198166b"

[[deps.JpegTurbo_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e06b451acfb1c6fa5ea753b5042207226271f455"
uuid = "aacddb02-875f-59d6-b918-886e6ef4fbf8"
version = "3.2.1+0"

[[deps.LAME_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "059aabebaa7c82ccb853dd4a0ee9d17796f7e1bc"
uuid = "c1c5ebd0-6772-5130-a774-d5fcae4a789d"
version = "3.100.3+0"

[[deps.LERC_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "6d7c65411dda4bfa0beb7490476122b4f805cf31"
uuid = "88015f11-f218-50d7-93a8-a6af411a945d"
version = "4.3.0+0"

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
git-tree-sha1 = "c4a2d15187970812e9fa58e7128a6a1f2d86b26c"
uuid = "23fbe1c1-3f47-55db-b15f-69d7ec21a316"
version = "0.16.18"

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

[[deps.LazyJLLWrappers]]
deps = ["Artifacts", "Libdl", "Pkg", "Preferences", "TOML"]
git-tree-sha1 = "4753919f2a12d14862eab9e4e4cfa2ed08af48d3"
uuid = "21706172-204c-4d4f-5420-656854206f44"
version = "1.2.7"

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
deps = ["Artifacts", "LazyJLLWrappers", "Libdl"]
git-tree-sha1 = "7b395350a0ba7cf31fd533af9f59ebc8eb144e08"
uuid = "94ce4f54-9a6c-5748-9c1c-f9c7231a4531"
version = "1.18.1"

[[deps.Libmount_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b8a91037379e1fd661e9b5ff3d7a770424b1f9f2"
uuid = "4b2f31a3-9ecc-558c-b454-b3730dcb73e9"
version = "2.42.4+0"

[[deps.Libtiff_jll]]
deps = ["Artifacts", "JLLWrappers", "JpegTurbo_jll", "LERC_jll", "Libdl", "XZ_jll", "Zlib_jll", "Zstd_jll"]
git-tree-sha1 = "aebd334d06cee9f24cea70bd19a39749daf73881"
uuid = "89763e89-9b03-5906-acba-b20f662cd828"
version = "4.7.3+0"

[[deps.Libuuid_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "9e887184f306b28dbfcff88cefbb0ec80f1aa9e0"
uuid = "38a345b3-de98-5d2b-a5d3-14cd9215e700"
version = "2.42.4+0"

[[deps.LinearAlgebra]]
deps = ["Libdl", "OpenBLAS_jll", "libblastrampoline_jll"]
uuid = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
version = "1.11.0"

[[deps.LogExpFunctions]]
deps = ["DocStringExtensions", "IrrationalConstants", "LinearAlgebra"]
git-tree-sha1 = "52847246e86dd3dd88c39716748c57fd2bc43dce"
uuid = "2ab3a3ac-af41-5b50-aa03-7779005ae688"
version = "1.0.6"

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

[[deps.MacroTools]]
git-tree-sha1 = "8411b920f59d8c0e5bab56748e0619275dc13bbb"
uuid = "1914dd2f-81c6-5fcd-8719-6d5c9610ff09"
version = "0.5.17"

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
git-tree-sha1 = "d9d20d6eb2a3290ba5c70a1c013b45305cc39c9e"
uuid = "e1d29d7a-bbdc-5cf2-9ac0-f12de2c33e28"
version = "1.2.1"

[[deps.Mmap]]
uuid = "a63ad114-7e13-5084-954f-fe012c677804"
version = "1.11.0"

[[deps.MozillaCACerts_jll]]
uuid = "14a3606d-f60d-562e-9121-12d972cd8159"
version = "2023.12.12"

[[deps.NaNMath]]
deps = ["OpenLibm_jll"]
git-tree-sha1 = "676c0f1c1c34224d6869675047a54b42fdc7b8c5"
uuid = "77ba4419-2d1f-58cd-9bb1-8ffee604a2e3"
version = "1.1.5"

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
git-tree-sha1 = "93b696c7ef253653f6a563aa2fe37cfad8cb5708"
uuid = "458c3c95-2e84-50aa-8efc-19380b2a3a95"
version = "3.5.10+0"

[[deps.OpenSpecFun_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "Libdl"]
git-tree-sha1 = "1346c9208249809840c91b26703912dff463d335"
uuid = "efe28fd5-8261-553b-a9e1-b2916fc3738e"
version = "0.5.6+0"

[[deps.Opus_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e2bb57a313a74b8104064b7efd01406c0a50d2ff"
uuid = "91d4177d-7536-5919-b921-800302f37372"
version = "1.6.1+0"

[[deps.OrderedCollections]]
git-tree-sha1 = "b079a6affebde167dad8ffe0d670b53917fbcb68"
uuid = "bac558e1-5e72-5ebc-8fee-abe8a469f55d"
version = "2.0.3"

[[deps.PCRE2_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "efcefdf7-47ab-520b-bdef-62a2eaa19f15"
version = "10.42.0+1"

[[deps.Pango_jll]]
deps = ["Artifacts", "Cairo_jll", "Fontconfig_jll", "FreeType2_jll", "FriBidi_jll", "Glib_jll", "HarfBuzz_jll", "JLLWrappers", "Libdl"]
git-tree-sha1 = "6c490af1fdadf975983184d5d6d6daea61acd830"
uuid = "36c8627f-9965-5494-a995-c6b170f724f3"
version = "1.58.3+0"

[[deps.Parsers]]
deps = ["Dates", "PrecompileTools"]
git-tree-sha1 = "e5ae52d1f4f19a9591d615cb0f1ef8d415b40933"
uuid = "69de0a69-1ddd-5017-9359-2bf0b02dc9f0"
version = "3.0.6"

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
git-tree-sha1 = "ddcc36fd83fb4cd459a53c891981697bde0d3de6"
uuid = "995b91a9-d308-5afd-9ec6-746e21dbc043"
version = "1.5.1"

[[deps.Plots]]
deps = ["Base64", "Contour", "Dates", "Downloads", "FFMPEG", "GR", "JLFzf", "JSON", "LaTeXStrings", "Latexify", "LinearAlgebra", "Measures", "NaNMath", "Pkg", "PlotThemes", "PlotUtils", "PrecompileTools", "Printf", "REPL", "Random", "RecipesBase", "RecipesPipeline", "Reexport", "RelocatableFolders", "Requires", "Scratch", "Showoff", "SparseArrays", "Statistics", "StatsBase", "TOML", "UUIDs", "UnicodeFun", "Unzip"]
git-tree-sha1 = "349d120e656ed21af02f039e350ae387a2a0417e"
uuid = "91a5bcdd-55d7-5caf-9e0b-520d859cae80"
version = "1.41.10"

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

[[deps.PrecompileTools]]
deps = ["Preferences"]
git-tree-sha1 = "5aa36f7049a63a1528fe8f7c3f2113413ffd4e1f"
uuid = "aea7be01-6a6a-4083-8856-8a6e6704d82a"
version = "1.2.1"

[[deps.Preferences]]
deps = ["TOML"]
git-tree-sha1 = "aef1987d90dcc2e2cbd919ad10b2d25bcce4f418"
uuid = "21216c6a-2e73-6563-6e65-726566657250"
version = "1.6.1"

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

[[deps.SpecialFunctions]]
deps = ["IrrationalConstants", "LogExpFunctions", "OpenLibm_jll", "OpenSpecFun_jll"]
git-tree-sha1 = "d1a08b3cb5d1470a2b6dc98ba644f1436d5a740f"
uuid = "276daf66-3868-5448-9aa4-cd146d93841b"
version = "2.9.2"

    [deps.SpecialFunctions.extensions]
    SpecialFunctionsChainRulesCoreExt = "ChainRulesCore"

    [deps.SpecialFunctions.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"

[[deps.StaticArrays]]
deps = ["LinearAlgebra", "PrecompileTools", "Random", "StaticArraysCore"]
git-tree-sha1 = "e2d2ac3446375f17ddd340b197c2ea9fffbb6daa"
uuid = "90137ffa-7385-5640-81b9-e52037218182"
version = "1.9.26"

    [deps.StaticArrays.extensions]
    StaticArraysChainRulesCoreExt = "ChainRulesCore"
    StaticArraysStatisticsExt = "Statistics"

    [deps.StaticArrays.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    Statistics = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"

[[deps.StaticArraysCore]]
git-tree-sha1 = "bf7e2d0d9ed9ac2a652fd598c0f784910cc759f2"
uuid = "1e83bf80-4336-4d27-bf5d-d5a4f845583c"
version = "1.4.5"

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
git-tree-sha1 = "85faad09701372d7cbd37f3d1acdc06986d495dc"
uuid = "2913bbd2-ae8a-5f71-8c99-4fb6c76f3a91"
version = "0.34.14"

[[deps.StructUtils]]
deps = ["Dates", "UUIDs"]
git-tree-sha1 = "d9cfc07e1d1a8985aa9d03870d642b5d7ab2cf33"
uuid = "ec057cc2-7a8d-4b58-b3b3-92acb9f63b42"
version = "2.12.1"

    [deps.StructUtils.extensions]
    StructUtilsDBInterfaceExt = ["DBInterface", "Tables"]
    StructUtilsDataFramesExt = ["DataFrames"]
    StructUtilsLazilyInitializedFieldsExt = ["LazilyInitializedFields"]
    StructUtilsMeasurementsExt = ["Measurements"]
    StructUtilsStaticArraysCoreExt = ["StaticArraysCore"]
    StructUtilsTablesExt = ["Tables"]

    [deps.StructUtils.weakdeps]
    DBInterface = "a10d1c49-ce27-4219-8d33-6db1a4562965"
    DataFrames = "a93c6f00-e57d-5684-b7b6-d8193f3e46c0"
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
git-tree-sha1 = "fa1ee5ad9fa54c034e5b076efb2040a271bfd891"
uuid = "ffd25f8a-64ca-5728-b0f7-c24cf3aae800"
version = "5.8.5+0"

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
git-tree-sha1 = "e975c358830aa5e4b102417c6a966d2a0bdc1940"
uuid = "4f6342f7-b3d2-589e-9d20-edeb45f2b2bc"
version = "1.8.14+1"

[[deps.Xorg_libXau_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "aa1261ebbac3ccc8d16558ae6799524c450ed16b"
uuid = "0c0b7dd1-d40b-584c-a123-a41640f87eec"
version = "1.0.13+0"

[[deps.Xorg_libXcursor_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXfixes_jll", "Xorg_libXrender_jll"]
git-tree-sha1 = "e1d55c0032160011d64a1fa689ab11b64af9655e"
uuid = "935fb764-8cf2-53bf-bb30-45bb1f8bf724"
version = "1.2.4+1"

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
git-tree-sha1 = "704274ca960c42049fd9bda089fc4be32af5cdca"
uuid = "a51aa0fd-4e3c-5386-b890-e753decda492"
version = "1.8.5+0"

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
git-tree-sha1 = "a54cf54677c9f6eac0d97e9d757c233b56bc21b9"
uuid = "ea2f1a96-1ddc-540d-b46f-429655e07cfa"
version = "0.9.13+0"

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
git-tree-sha1 = "9a5e6e8f1a7c40941465c04840145e527f0d6b4b"
uuid = "35661453-b289-5fab-8a00-3d9160c6a3a4"
version = "1.5.0+0"

[[deps.Xorg_xkeyboard_config_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xkbcomp_jll"]
git-tree-sha1 = "df77b22eb77051b3d0ef30aab979684f7482c66f"
uuid = "33bec58e-1273-512f-9401-5d533626f822"
version = "2.48.0+0"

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
git-tree-sha1 = "d8ddbe9d8bcde5bde9aa55c26020e6f53683fba6"
uuid = "3161d3a3-bdf6-5164-811a-617609db77b4"
version = "1.6.0+1"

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
git-tree-sha1 = "21e05cef1411bfe6b22a1ca8cbdc64a297d4b447"
uuid = "a4ae2306-e953-59d6-aa16-d00cac43593b"
version = "3.15.3+0"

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
git-tree-sha1 = "f4b5792967cc898b39fe56ef7c93e0075d2027f4"
uuid = "f638f0a6-7fb0-5443-88ba-1cc74229b280"
version = "3.0.0+0"

[[deps.libinput_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "eudev_jll", "libevdev_jll", "mtdev_jll"]
git-tree-sha1 = "a0b057654f8888fb1e13422febfaf1b7cf90b636"
uuid = "36db933b-70db-51c0-b978-0f229ee0e533"
version = "1.30.4+0"

[[deps.libpng_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "1fcd6cf05d23adab0b5ffc496d020537215751dc"
uuid = "b53b4c65-9356-5827-b1ea-8c7a1a84506f"
version = "1.6.59+1"

[[deps.libva_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll", "Xorg_libXext_jll", "Xorg_libXfixes_jll", "libdrm_jll"]
git-tree-sha1 = "21cbc8fc2ac0bb182ed461e556d9c062ae6a3164"
uuid = "9a156e7d-b971-5f62-b2c9-67348b8fb97c"
version = "2.24.1+0"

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
git-tree-sha1 = "259b60b03674ab6a9eb638ec31b8705762c4c31d"
uuid = "1270edf5-f2f9-52d2-97e9-ab00b5d0237a"
version = "10165.0.0+0"

[[deps.x265_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "2157099b8ffffc130d5ebc67d38ea501b6101f97"
uuid = "dfaa095f-4041-5dcd-9319-2fabd8486b76"
version = "4.2.0+0"

[[deps.xkbcommon_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxcb_jll", "Xorg_xkeyboard_config_jll"]
git-tree-sha1 = "a1fc6507a40bf504527d0d4067d718f8e179b2b8"
uuid = "d8fb68d0-12a3-5cfd-a85a-d49703b185fd"
version = "1.13.0+0"
"""

# ╔═╡ Cell order:
# ╟─c698d826-e3f6-4f49-9df2-86d10109aa0b
# ╠═22463ea4-0478-45f0-ba9c-9c23bf70c10b
# ╟─48742f9c-3471-4b26-a12a-376a99938b05
# ╟─1097d037-e137-48a3-bf2a-b400f46a7e03
# ╠═c1927fd1-0fb0-4ab1-af4b-c980362b003d
# ╠═85064956-0e24-449d-9110-7f1fa3242f6d
# ╠═a91b3c4d-2e5f-41a8-9b0c-112233445501
# ╟─359ce03a-41e3-4d23-b9de-9891bbf44c99
# ╠═57e8f99d-9fc7-4e43-9185-06a328fc2426
# ╠═b712c8d3-4f1a-49e2-8b31-223344556602
# ╠═c823d9e4-502b-4af3-9c42-334455667703
# ╠═d934eaf5-613c-4b04-ad53-445566778804
# ╟─e045fb06-724d-4c15-be64-556677889905
# ╟─3012684b-e46c-4eb9-bbf0-758610562066
# ╠═78a5645f-326e-4611-9f14-92739e426bc6
# ╠═f1560c17-835e-4d26-cf75-66778899aa06
# ╟─02671d28-946f-4e37-d086-778899aabb07
# ╟─21418261-f1c9-4f2b-bd76-891a40f6b132
# ╠═1752c389-6f18-455a-870d-78f67e3a16fb
# ╠═13782e39-a570-4f48-e197-8899aabbcc08
# ╟─24893f4a-b681-4059-f208-99aabbccddee
# ╟─818928e1-babb-46bf-8bfe-8044be3102a9
# ╠═a2a98e80-6480-4c4a-a59c-7f6d1caf6ed7
# ╟─359a405b-c792-416a-8319-aabbccddeeff
# ╠═460b516c-d8a3-427b-942a-bbccddeeff00
# ╟─571c627d-e9b4-438c-a53b-ccddeeff0011
# ╠═682d738e-fac5-449d-b64c-ddeeff001122
# ╟─793e849f-0bd6-45ae-c75d-eeff00112233
# ╟─fc8b35cd-ac79-452d-874d-0d95a942510c
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
