# Trayectorias con conjuntos privados entre las filas activas

Tony Montero Canete · 27 de diciembre de 2026 · [Problema 902 de Erdős](https://erdosproblemaday.com/problem/902)

Consideremos un torneo de orden $M$ con orientaciones independientes y justas. Usamos $p=2^{-n}$, $\lambda=Mp$,
$L=\ln 2$, $O_x=\{y:x\to y\}$ y $D(S)=\{x:S\subseteq O_x\}$.
Para una lista ordenada de jugadores distintos $P=(v_1,\ldots,v_n)$ definimos
$$
 R_0=V,\qquad R_j=D(\{v_1,\ldots,v_j\}),\qquad
 W_j=R_{j-1}\cap O_{v_j}.
$$
Una lista certificada tiene $R_n=\varnothing$ y en cada $W_j$ un
$n$-conjunto $T_j$ tal que $D(T_j)=\{v_j\}$ y nadie de $T_j$ vence
a todos los demás de $T_j$. Esta última condición evita respuestas
por la diagonal. Los $W_j$ son disjuntos y los $v_j$ distintos.

**Resultado.** Para constantes $c_0>0$ y $0<c_-<\sqrt 2 L<c_+$
se tienen las siguientes conclusiones con probabilidad tendente a uno.

* Si $c_0 n\le\lambda\le c_- n^{3/2}$, existe una lista certificada.
* Si $\lambda\ge c_+ n^{3/2}$, no existe, aun omitiendo la condición
  interna en los $T_j$ y la condición $R_n=\varnothing$.

La primera prueba, más directa, cubre hasta $(1-\delta)n\ln n$.
La segunda da el resultado completo para este tipo de certificado.

## Qué garantiza el certificado

En el [juego de márgenes](margins.md), exíjase además
que el siguiente conjunto activo sea $R\cap D(\{x\})$ para un único
objetivo aleatorio $x\in V$. Sólo se usan perfiles para los que existe al menos una distribución admisible de objetivos. Los márgenes se comprueban solo sobre $R$.
En la rama que viene siguiendo $P$ se pide $b=1-\varepsilon/n$ sobre
$T_j$ y $c$ fuera, con $0<\varepsilon<1$ y
$$
 0<c\le\min(\varepsilon/(nM),2^{-n/\varepsilon}).
$$
El perfil satisface la restricción global, pues
$nD(b\Vert c)\le nb\ln(1/c)\le n\ln(1/(2c))$.
Es realizable mediante $(1-\varepsilon/n)\delta_{v_j}+(\varepsilon/n)u_V$.
La parte uniforme elimina a cada fila al menos cuando la elige como
objetivo. Por unión, cualquier respuesta admisible tiene probabilidad
al menos $1-\varepsilon$ de eliminar todo $T_j$. El único objetivo
que lo hace es $v_j$. Por tanto la probabilidad de vaciar en $n$
pasos es al menos $(1-\varepsilon)^n$ siguiendo esa rama. En cualquier
otra rama se puede pedir simplemente $c$ en todas las coordenadas.

Si la restricción de probabilidad exige victoria estricta $\Pr(x\to y)\ge b_y$ y la actualización sigue siendo $R\cap D(\{x\})$, basta
$D(T_j)=\{v_j\}$. La misma mezcla funciona siempre que toda fila
tenga algún predecesor, lo cual falla con probabilidad a lo sumo
$M2^{1-M}$.

## Estimación común para las primeras rondas

Fijada una lista inyectiva $P$, clasifiquemos a los jugadores de un bloque ajeno a $P$
por su primera derrota contra la lista, con valor $\infty$ si no
pierden. Tras revelar solo estas categorías, cada jugador de categoría
$j$ vence a los anteriores, pierde con $v_j$ y conserva independientes
los resultados posteriores. Sean $h$ jugadores de esta categoría
elegidos por etiquetas fijas. Permitimos otros condicionamientos que
no toquen las aristas aún libres incidentes con estos $h$ jugadores.

Sea $X$ el número de $n$-subconjuntos de esos jugadores privados de
$v_j$, prescindiendo de la condición interna. Cada uno tiene probabilidad
$a=(1-p)^{M-n-j}$, pues los $j-1$ anteriores fallan automáticamente.
Para dos subconjuntos con intersección $t$, ignoremos las exigencias a
los jugadores de su diferencia simétrica. La probabilidad conjunta
dividida por $a^2$ queda acotada por
$$
 (1-p)^{-2n}\exp\left(\frac{\lambda(2^t-1)p}{(1-p)^2}\right). \tag{1}
$$
En efecto, cada uno de los $M-j-2n+t$ jugadores restantes evita
ambos conjuntos con probabilidad $1-2p+2^t p^2$. Esta cota incluye
la diagonal. La razón de segundos momentos queda acotada superiormente promediando
(1) con $t$ igual a la intersección de dos $n$-conjuntos uniformes
independientes entre $h$ puntos.

En las dos situaciones siguientes $\operatorname{Var}X/(\mathbb EX)^2=o(1/n)$.

1. Si $\lambda\le(1-\delta)n\ln n$, $0<\delta<1$, y
   $h=\lceil n^{2-\delta/2}\rceil$, para $t\le(1-\delta/8)n$
   el exceso sobre uno en (1) es exponencialmente pequeño. Para
   $t>(1-\delta/8)n$ la probabilidad total es como máximo
   $2^n(n/h)^{(1-\delta/8)n}$. Esto absorbe incluso
   $\exp((1+o(1))\lambda)$, pues
   $(1-\delta/8)(1-\delta/2)>1-\delta$.
2. Si $\lambda\le c_- n^{3/2}$ y
   $\ln h\ge(c_-+\eta)\sqrt n$ para $\eta>0$ fijo, se usa
   $2^{t-n}\le t/n$ para $1\le t\le n$ junto con
   $\Pr(t=u)\le(n^2/h)^u$. La suma para $t\ge1$ es
   $O(\exp(-\eta\sqrt n/2))$ y para $t=0$ el exceso es $O(np)$.

Por Chebyshev $X\ge\mathbb EX/2$ salvo probabilidad $o(1/n)$.
La esperanza de la parte con fuente interna es $2np\,\mathbb EX$
por independencia de las aristas internas. Por Markov la probabilidad
de que se lleve al menos $\mathbb EX/2$ es a lo sumo $4np$.
Cabe así tomar la unión sobre todas las rondas.

## Primera prueba por tamaños de las clases

Supongamos $c_0n\le\lambda\le(1-\delta)n\ln n$ y usemos $h$ del
primer caso. Separemos un bloque $A$ de $\lfloor M^{1/4}\rfloor$
vértices, $B=V\setminus A$ y $N=|B|$. Sea
$$
 s=\left\lceil\log_2(4h/(Np))\right\rceil,\quad
 q=2^{s-n},\quad m=sh.
$$
Entonces $s=O(\ln n)$ y $4h\le Nq<8h$. Para cada lista inyectiva
$P$ de $n$ elementos de $A$, el evento $E_P$ pide que las últimas
$s$ categorías finitas de $B$ tengan exactamente $h$ miembros cada
una y que la categoría infinita esté vacía. La probabilidad es
$$
 a_0=(N)_m (1-q)^{N-m}\prod_{j=n-s+1}^n\frac{2^{-jh}}{h!}
 \ge \exp(-O(h\ln^2 n))=\exp(-o(n^2)),
$$
donde $(N)_m$ es factorial descendente. Para la cota basta
$(N)_m\ge(N/2)^m$, $h!\le h^h$ y $N2^{-j}\ge Np$.

Contemos las listas que cumplen $E_P$. Para dos listas que comparten
$r\le n/2$ etiquetas, comparemos la distribución conjunta de categorías
por jugador de $B$ con dos experimentos independientes, agrupando las
categorías tempranas en una sola. Llámese tardía cualquier otra,
incluida $\infty$. La razón de probabilidades es a lo sumo
$1+2^r q^2/(1-q)^2$ para dos tempranas, $1/(1-q)$ si solo una es
temprana y $2^r$ si ambas son tardías. En el último caso se comparten
a lo sumo $r$ bits. El primero sigue de que la probabilidad de dos
tardías es a lo sumo $2^r q^2$.

En el modelo independiente condicionado a los dos eventos las dos
uniones de categorías tardías son $m$-subconjuntos uniformes
independientes de $B$. Si su intersección tiene tamaño $I$,
$\mathbb E 2^{rI}\le(1+2^r m/N)^m$ por expansión sobre subconjuntos.
Por tanto
$$
 \frac{\Pr(E_P\cap E_{P'})}{a_0^2}
 \le\exp(O(N2^r q^2+mq+2^r m^2/N))=1+o(1).
$$
Los pares con $r>n/2$ son una fracción $\exp(-\Omega(n^2))$,
pues compartir al menos $u$ etiquetas cuesta a lo sumo
$(n^2/|A|)^u$. Su contribución relativa es despreciable incluso
con la cota $1/a_0$. El número de listas se concentra.

Condicionalmente a $E_P$, las categorías tempranas tienen medias
$(N-m)2^{-j}/(1-q)\ge(4-o(1))h$. Por Chernoff todas tienen al
menos $h$ miembros salvo probabilidad $o(1)$. Tampoco hay en
$A\setminus P$ un predecesor común de $P$ salvo probabilidad
$|A|p=o(1)$. Apliquemos la estimación común tras revelar la
clasificación completa de $B$. La proporción de fallos en esperanza
es $o(1)$ para cada lista condicionada. Markov y la concentración
anterior dan una lista certificada.

## Segunda prueba por elección simultánea de los últimos testigos

Supongamos $c_0n\le\lambda\le c_-n^{3/2}$. Fijemos $\eta>0$ y
$$
 s=\left\lceil\frac{c_-+3\eta}{L}\sqrt n\right\rceil,\qquad
 J=\{n-s+1,\ldots,n\},\qquad d=\lfloor 2^n/n^4\rfloor.
$$
Tomemos bloques disjuntos $A,B_0,(B_j)_{j\in J}$ de tamaño $d$
y sea $C$ el resto. Contemos las elecciones de una lista inyectiva
$P$ en $A$ y $T_j\in\binom{B_j}n$ para $j\in J$ que cumplen

* $T_j\subseteq W_j$ para $j\in J$,
* ningún miembro de $C$ vence a todo $P$ ni a todo $T_j$ para
  ningún $j\in J$.

Para una elección fija la probabilidad es exactamente
$$
 2^{-n\sum_{j\in J}j}(1-p)^{(s+1)|C|}. \tag{2}
$$
Sean $r=|P\cap P'|$ y $t_j=|T_j\cap T'_j|$ para dos elecciones
independientes uniformes. Estos solapamientos son independientes.
Para cada uno $U$ de ellos se cumple
$\Pr(U=u)\le(n^2/d)^u=\exp((-Ln+O(\ln n))u)$.
Pongamos $\Lambda=\lambda/(1-p)^2$. El cociente entre la
probabilidad conjunta y el cuadrado de (2) es como máximo
$$
 2^{\sum_{j\in J}\min(j,r)t_j}
 \exp\left(\Lambda p\left[2^r-1+\sum_{j\in J}(2^{t_j}-1)\right]\right).
 \tag{3}
$$
En el primer factor cada blanco compartido ahorra a lo sumo
$\min(j,r)$ orientaciones. Las exigencias incompatibles cuestan
cero. En el segundo, las pruebas de cada fila de $C$ contra cada
bloque son independientes y se usa de nuevo la probabilidad
$1-2p+2^u p^2$.

Elijamos $K>c_-/L+2$. Si $r\le n-K\sqrt n$, el factor exponencial
asociado a $r$ es $1+o(1)$ uniformemente. Promediando cada factor
de $t_j$ y usando $(2^u-1)p\le u/n$, su parte para $u\ge1$ se acota
por la suma geométrica de términos
$$
 \exp\big((-LK\sqrt n+O(\ln n)+\Lambda/n)u\big).
$$
Es exponencialmente pequeña en $\sqrt n$, incluso tras multiplicar
los $s$ factores completos se obtiene a lo sumo $1+o(1)$.

Si $r>n-K\sqrt n$, la probabilidad de ese valor de $r$, incluido
su factor exponencial en (3), es a lo sumo
$\exp(-Ln^2+O(n^{3/2}+n\ln n))$. Para cada $j$ el logaritmo del
factor promediado se acota por
$$
 \ln(n+1)+(\Lambda-Ln(n-j))_++O(n\ln n),
$$
maximizando en $0\le u\le n$ la cota lineal anterior con $j$ en
lugar de $r$. La suma sobre $j$ es a lo sumo
$$
 \sum_{a\ge0}(\Lambda-Lna)_+ + O(n^{3/2}\ln n)
 \le \frac{\Lambda^2}{2Ln}+\Lambda+O(n^{3/2}\ln n)
 \le \left(\frac{c_-^2}{2L}+o(1)\right)n^2.
$$
Como $c_-^2/(2L)<L$, esta parte es despreciable aun sumando sobre
$r$. El segundo momento relativo es $1+o(1)$.

Fijemos una elección y condicionemos al evento (2). Los miembros
de $T_j$ fallan contra $P$ por la derrota con $v_j$. Los demás
posibles predecesores de $P$ fuera de $C\cup P$ tienen probabilidad
$p$ de serlo. Para cada $T_j$ los $v_i$ anteriores fallan y todos
los demás rivales fuera de $C\cup T_j\cup\{v_j\}$ tienen probabilidad
a lo sumo $p$ de vencer a todo $T_j$. Las aristas internas quedan
libres. Por unión las condiciones faltantes de las últimas rondas y
de $R_n$ fallan con probabilidad $O((s+2)^2dp+snp)=o(1)$.

Para las primeras rondas clasifiquemos los miembros de $B_0$.
Nada de (2) tocó sus aristas. La categoría $j\le n-s$ tiene
media $d2^{-j}\ge d2^{s-n}\ge\exp((c_-+2\eta)\sqrt n)$ para
$n$ grande. Por Chernoff podemos tomar
$h=\lceil\exp((c_-+\eta)\sqrt n)\rceil$ en todas ellas. Por la
estimación común fallan con probabilidad $o(1)$. Estas dos cotas
condicionales se combinan por unión, sin condicionar el análisis
temprano al éxito tardío. Como en la primera prueba, Markov sobre
los fallos y la concentración del recuento terminan la demostración.

## Cota superior para las listas certificadas

Si $\lambda\sim c_+n^{3/2}$, tomemos
$s=\lceil\lambda/(Ln)\rceil$, $J=\{n-s+1,\ldots,n\}$.
Contemos únicamente $P$ y los $T_j$ de las últimas $s$ rondas.
Los $T_j$ son disjuntos y pueden contener objetivos posteriores,
pero ningún $v_i$ con $i\le j$. Las $n\sum_{j\in J}j$ orientaciones
que prescriben $T_j\subseteq W_j$ son todas distintas. En efecto,
si un blanco es $v_a\in T_j$, cada arista prescrita entre ese
blanco y otro objetivo $v_i$ cumple $i\le j<a$, por lo que el
extremo de mayor índice identifica al blanco y este identifica
a su única clase.

Los jugadores exteriores a $P\cup\bigcup T_j$ deben evitar todos
los $T_j$. Así el número esperado de elecciones válidas es a lo sumo
$$
 M^n\binom Mn^s\,2^{-n\sum_{j\in J}j}
 (1-p)^{s(M-n-sn)}.
$$
Su logaritmo es a lo sumo
$$
 Ln^2-\sum_{a=0}^{s-1}(\lambda-Lna)+O(n^{3/2}\ln n)
 =\left(L-\frac{c_+^2}{2L}+o(1)\right)n^2,
$$
que tiende a menos infinito. Para cubrir también todos los órdenes mayores, fijamos $s=\lceil c_+\sqrt n/L\rceil$ y partimos de $M=\lceil c_+ n^{3/2}2^n\rceil$, con el mismo cálculo. Al incrementar $M$ en uno, la cota para la esperanza se multiplica por
$$
 (1+1/M)^n\left(\frac{M+1}{M+1-n}\right)^s(1-p)^s.
$$
Su logaritmo es a lo sumo $n/M+sn/(M+1-n)-sp<0$ para todos esos órdenes y $n$ suficientemente grande. Esto prueba la cota superior.

## Pendiente

El certificado obliga a seguir una lista concreta con probabilidad
arbitrariamente próxima a uno. La ausencia de tales listas no decide
el juego de márgenes sobre activos con respuestas reales. Queda
estudiar los perfiles generales y las estrategias que aceptan varias
respuestas posibles o solo necesitan una rama de probabilidad positiva.
También queda localizar términos inferiores de la transición de este
certificado. La cuenta no resuelve el orden mínimo de un torneo $S_n$.

OpenAI Codex (GPT-6) desarrolló y redactó esta prueba bajo la dirección del autor.
