# Tres términos del umbral para imponer una trayectoria o aceptar varias respuestas

Tony Montero Canete · 27 de diciembre de 2026 · [Problema 902 de Erdős](https://erdosproblemaday.com/problem/902)

Sea $V$ un torneo aleatorio de orden $M$ con orientaciones independientes y justas. Escribamos $O_x$ para los jugadores a los que vence $x$ y $D(S)$ para los que vencen a todo $S$. Ponemos
$$
 L=\ln 2,\qquad p=2^{-n},\qquad \lambda=Mp,\qquad C=\sqrt{2}\,L,
$$
$$
 \lambda_*(n)=C n^{3/2}+\tfrac12 n\ln n+
 \big(1+\ln C-\tfrac32 L\big)n.
$$

Partimos de $R=V$. En cada paso se pide $T\subseteq R$ con $|T|\le n$ y
$$
 E(T)=\{x:D(\{x\})\cap T=\varnothing\}\ne\varnothing.
$$
La respuesta puede ser cualquier $x\in E(T)$ y deja $R\cap D(\{x\})$ como conjunto activo. Se permite $T=\varnothing$. Una estrategia ganadora vacía el conjunto en a lo sumo $n$ pasos para toda secuencia de respuestas. Ambos jugadores conocen el torneo.

Una **lista certificada** es una lista inyectiva $P=(v_1,\ldots,v_n)$ con $D(P)=\varnothing$ y con un $n$-conjunto
$$
 T_j\subseteq W_j=D(\{v_1,\ldots,v_{j-1}\})\cap O_{v_j}
$$
en cada paso, tal que $D(T_j)=\{v_j\}$ y ningún miembro de $T_j$ vence a los demás de $T_j$. Identificamos una lista con su conjunto de etiquetas al aplicar $D$ o tomar intersecciones. La condición interna da $E(T_j)=\{v_j\}$, de modo que la lista proporciona una estrategia ganadora.

**Teorema.** Para cualesquiera constantes $c_0,\delta>0$, con probabilidad tendente a uno cuando $n\to\infty$ se cumple lo siguiente.

* Si $c_0n\le\lambda\le\lambda_*(n)-\delta n$, existe una lista certificada.
* Si $\lambda\ge\lambda_*(n)+\delta n$, no existe estrategia ganadora.

Así, los tres términos coinciden para la lista y para el juego con continuaciones distintas. Por los resultados principales de [la nota sobre listas](shells.md) y [la nota sobre ramificaciones](branches.md) basta trabajar en el intervalo
$$
 (C/2)n^{3/2}\le\lambda\le 2C n^{3/2}. \tag{1}
$$
Los errores de las estimaciones que siguen son uniformes en (1) salvo las evaluaciones indicadas en los extremos $\lambda_*(n)\pm\delta n$.

## El coste de las últimas rondas

Para $a=n-j$, el número de elecciones de un conjunto de tamaño $n$ multiplicado por el coste de sus orientaciones frente a los primeros $j$ objetivos tiene logaritmo
$$
 \ln\left[\binom Mn 2^{-jn}\right]=Lna+n\ln(e\lambda/n)+O(\ln n).
$$
Evitar otros ganadores cuesta aproximadamente $\lambda$ en el logaritmo. Definimos
$$
 X=\lambda-n\ln(e\lambda/n),\qquad
 F=\sum_{a\ge0}(X-Lna)_+
   =\frac{X^2}{2Ln}+\frac X2+O(n), \tag{2}
$$
donde $u_+=\max(u,0)$. La última igualdad resulta de sumar la progresión hasta $\lfloor X/(Ln)\rfloor$. Además hay que evitar que alguien venza a toda la lista, lo que aporta otro $\lambda$. Para $\lambda=\lambda_*(n)+z n$ con $z$ fijo,
$$
 X=C n^{3/2}+(z-3L/2)n+o(n),\qquad
 F+\lambda=Ln^2+\sqrt 2\,z n^{3/2}+o(n^{3/2}). \tag{3}
$$
En (1), $X$ y $F+\lambda$ son crecientes en $\lambda$.

## Existencia de una lista certificada

Suponemos $\lambda\le\lambda_*(n)-\delta n$. Fijamos $\eta>0$ y ponemos
$$
 s=\left\lceil\frac{2C+3\eta}{L}\sqrt n\right\rceil,\quad
 J=\{n-s+1,\ldots,n\},\quad d=\lfloor 2^n/n^4\rfloor.
$$
Separamos dos bloques $A,B_0$ de tamaño $d$ y llamamos $B$ al resto. Elegimos una lista inyectiva $P$ en $A$ y una familia ordenada de $n$-conjuntos disjuntos $T_j$, $j\in J$, todos en **el mismo** bloque $B$. Esto conserva el factor de Stirling en (2). El conjunto de filas exteriores depende de la elección y es $U=B\setminus\bigcup_{j\in J}T_j$. Contamos las elecciones que satisfacen

* $T_j\subseteq W_j$ para $j\in J$,
* ningún miembro de $U$ vence a todo $P$ ni a todo $T_j$ para ningún $j\in J$.

Para cada elección la probabilidad es
$$
 q=2^{-n\sum_{j\in J}j}(1-p)^{(s+1)|U|}. \tag{4}
$$
Las orientaciones prescritas usan pares distintos y las pruebas de las filas de $U$ usan otros pares, independientes entre filas y entre conjuntos.

### Dos elecciones y sus intersecciones

Tomemos dos elecciones independientes uniformes antes de mirar el torneo. Sean
$$
 r=|P\cap P'|,\qquad u_{j\ell}=|T_j\cap T'_\ell|\quad (j,\ell\in J).
$$
La variable $r$ es independiente de la matriz $(u_{j\ell})$. Para elecciones fijas, el cociente entre la probabilidad conjunta de (4) y $q^2$ está acotado por
$$
 \exp\left(
 L\sum_{j,\ell}\min(j,\ell,r)u_{j\ell}
 +\lambda p\left[2^r+\sum_{j,\ell}2^{u_{j\ell}}\right]+o(1)
 \right). \tag{5}
$$
En efecto, cada fila compartida por dos testigos ahorra a lo sumo $\min(j,\ell,r)$ orientaciones. Las prescripciones incompatibles dan probabilidad cero. Para las demás pruebas conservamos solo las filas de $U\cap U'$, que no intervienen en esas orientaciones. Por los dos primeros términos de inclusión y exclusión, la probabilidad de que una fila evite los $2(s+1)$ conjuntos es a lo sumo
$$
 1-2(s+1)p+p^2\left[2^r+\sum_{j,\ell}2^{u_{j\ell}}+O(s^2)\right].
$$
Las demás parejas son disjuntas. Tomando logaritmos con $\ln(1+x)\le x$ y restando $2(s+1)|U|\ln(1-p)$, el error adicional es $O(s^2np+s^2Mp^2)=o(1)$, pues se omitieron a lo sumo $sn$ filas de cada elección. Esto prueba (5).

Para que $r=v$ han de aparecer en $P'$ al menos $v$ etiquetas de $P$. Escogiéndolas y escribiendo $(x)_v$ para el factorial descendente tenemos
$$
 \Pr(r=v)\le \binom nv\frac{(n)_v}{(d)_v}
 \le\binom nv(n/d)^v\le(n^2/d)^v.
$$
Para la matriz ponemos $Q=n^2/(|B|-sn)$ y usamos las dos cotas
$$
 \Pr((u_{j\ell})=(w_{j\ell}))\le
 \prod_{j,\ell}\frac{\binom{n}{w_{j\ell}}^2 w_{j\ell}!}{(|B|-sn)^{w_{j\ell}}}
 \le\prod_{j,\ell}\frac{Q^{w_{j\ell}}}{w_{j\ell}!}. \tag{6}
$$
Fijemos la primera familia y representemos la segunda por una inyección uniforme en $B$ de $sn$ posiciones agrupadas por conjuntos. Para $w$ coincidencias en una celda podemos especificar etiquetas, posiciones y una biyección de a lo sumo $\binom nw^2w!\le n^{2w}/w!$ formas. Las especificaciones compatibles de $v$ coincidencias en total cuestan a lo sumo $(|B|-sn)^{-v}$. Podemos elegir la cota más precisa de (6) en unas celdas y la más sencilla en las demás. En particular
$$
 \ln Q=-Ln+2\ln n-\ln\lambda+o(1),\qquad Q\le K_0\sqrt n\,2^{-n}
$$
para una constante $K_0$ en (1).

### El segundo momento a precisión $o(n^{3/2})$ en el logaritmo

Fijemos $K>2C/L+2$. Si $r\le n-K\sqrt n$, el factor por $2^r$ en (5) es $1+o(1)$. Al promediar el resto mediante (6) se puede sumar independientemente sobre los valores posibles de cada celda, lo que amplía la suma. El término constante $\lambda p$ de cada $\lambda p2^u$ cuesta en total $o(1)$. Para $1\le u\le n$ usamos $(2^u-1)p\le u/n$ por convexidad. La suma de los términos positivos de cada celda queda acotada por
$$
 \sum_{u=1}^n\exp\left[\big(-LK\sqrt n+O(\ln n)+\lambda/n\big)u\right]
 =e^{-\Omega(\sqrt n)}.
$$
Hay $s^2=O(n)$ celdas, luego la contribución relativa de este régimen es a lo sumo $1+o(1)$.

Consideremos ahora $r=n-b>n-K\sqrt n$. La probabilidad de ese valor, con su factor en (5), tiene logaritmo a lo sumo
$$
 -Ln^2+Lnb+\lambda+O(n\ln n). \tag{7}
$$
Para una celda $(j,\ell)$ escribamos $a=\max(n-j,n-\ell)$ y $a'=\max(a,b)$. Su contribución al logaritmo en (5) y (6) es a lo sumo
$$
 \ln\left(\frac{(Q2^{n-a'})^u}{u!}\right)+\lambda p2^u. \tag{8}
$$
Si $u\le n/2$, (8) es a lo sumo $K_0\sqrt n\,2^{-a}+\lambda 2^{-n/2}$, usando $z^u/u!\le e^z$. Hay $2a+1$ celdas con valor $a$ y $\sum_{a\ge0}(2a+1)2^{-a}<\infty$. Su coste total es $O(\sqrt n)$.

Si $u=n$ usamos en lugar de (8) el primer producto de (6). Por Stirling y $\ln(|B|-sn)=\ln M+o(1/n)$ la cota para esa celda es
$$
 \ln\left(\frac{n!}{(|B|-sn)^n}\right)+Ln(n-a')+\lambda
 =X-Lna'+O(\ln n).
$$
Para $n/2<u<n$, por $u!\ge(u/e)^u$, (8) es a lo sumo
$$
 u\left(-\ln(e\lambda/n)+2+\ln(n/u)-La'+o(1)\right)+\lambda p2^u.
$$
Aquí $p2^u\le(2/3)u/n$ para $n$ grande, ya que $2^u/u$ es creciente y en $n-1$ la razón correspondiente es $n/(2(n-1))$. El ahorro $\lambda/(3n)$ en el coeficiente de $u$ absorbe $2+\ln(n/u)+o(1)\le 2+L+o(1)$. Así la última expresión es a lo sumo $(u/n)(X-Lna')$. Por tanto para toda celda con $u>n/2$ la cota es $(X-Lna')_++O(\ln n)$. En cada fila de la matriz hay a lo sumo una de estas celdas porque su suma es a lo sumo $n$. El total de estas celdas queda acotado por
$$
 \sum_{i\ge0}(X-Ln\max(i,b))_+ + o(n^{3/2}). \tag{9}
$$
Si $b\le X/(Ln)$ la suma es $F-Lnb(b+1)/2$. Esta pérdida compensa $Lnb$ en (7), pues $b$ es entero. Si $b>X/(Ln)$ la suma es cero y (7) es $-Ln^2+O(n^{3/2})$.

Hay como máximo $(n+1)^{1+s^2}$ valores de $r$ y la matriz juntos. Su logaritmo es $o(n^{3/2})$. Por (3), (7) y (9), la contribución del segundo régimen es $o(1)$, ya que
$$
 -Ln^2+F+\lambda+o(n^{3/2})\le
 (-\sqrt 2\,\delta+o(1))n^{3/2}.
$$
Así, el número de elecciones contadas en (4) dividido por su esperanza converge en probabilidad a uno.

### Condiciones que faltan

Fijemos una elección y condicionemos a (4). Cada miembro de $T_j$ pierde contra $v_j$ y por ello falla contra $P$. Fuera de $U\cup P\cup\bigcup T_j$ cada posible predecesor de $P$ tiene probabilidad $p$ de serlo. Para vencer a $T_j$ los $v_i$ con $i<j$ fallan y los de índice mayor conservan probabilidad $p$, al igual que los miembros de los demás $T_\ell$ y los jugadores de $(A\setminus P)\cup B_0$. Las aristas internas de $T_j$ siguen libres. Por unión, completar las condiciones de las últimas rondas y de $D(P)$ falla con probabilidad $O((s+1)(d+sn)p+snp)=o(1)$.

Las aristas incidentes con $B_0$ no se tocaron. Clasifiquemos a sus miembros por su primera derrota contra $P$. Para $j\le n-s$ la categoría $j$ tiene media $d2^{-j}\ge\exp((2C+2\eta)\sqrt n)$ para $n$ grande. Por Chernoff, con probabilidad $1-o(1)$ cada categoría de estas contiene al menos $h_0=\lceil\exp((2C+\eta)\sqrt n)\rceil$ miembros. El caso 2 de la [estimación común para las primeras rondas](shells.md#estimación-común-para-las-primeras-rondas) vale para cualquier constante $A_0>0$, pues su prueba solo usa $\lambda/n\le A_0\sqrt n$ y $\ln h_0\ge(A_0+\eta)\sqrt n$. Con $A_0=2C$ proporciona los testigos privados sin fuente interna en todas ellas con probabilidad $1-o(1)$. Se aplica tras revelar las categorías y sin condicionar al éxito de las reparaciones anteriores. La probabilidad de cualquier fallo, condicionada solo a (4), es $o(1)$ uniforme. Por Markov el número de elecciones fallidas es $o(1)$ veces la esperanza del recuento en probabilidad. Su concentración da una lista certificada.

## Exclusión de estrategias ganadoras

Suponemos $\lambda\ge\lambda_*(n)+\delta n$ dentro de (1). En esta parte usamos
$$
 s=\lfloor\sqrt{2n}-n^{1/5}\rfloor,\quad
 d=\lceil4\log_2 n\rceil,\quad H=\lceil n^{3/4}\rceil,\quad
 m=\lceil(\ln n)^4\rceil,\quad k=n.
$$
Llamamos **alto** a un paso con $|E(T)|>H$ y **bajo** a cualquier otro. Supongamos que existe una estrategia ganadora. Prolonguémosla con pruebas vacías después de vaciar el conjunto. Nos limitamos a respuestas sin repeticiones. En efecto, para $T\ne\varnothing$ todos sus miembros vencen a los objetivos anteriores, que por ello están fuera de $E(T)$. Si $T=\varnothing$ cabe elegir cualquier etiqueta nueva.

Fijemos un prefijo alcanzado de $n-s$ respuestas distintas. Entre las continuaciones inyectivas elijamos una que minimice el número $h$ de pasos altos de las últimas $s$ rondas. Llamemos $P$ a la lista completa así elegida. Todas las continuaciones consideradas, incluida $P$, tienen $n$ etiquetas distintas y carecen de predecesor común.

### Cuando $h>d$

Construimos $k$ listas sucesivas con ese prefijo. Dadas las listas anteriores, para elegir una nueva probemos respuestas uniformes entre las permitidas sin repetición en los primeros $d$ pasos altos de esta continuación. En los demás pasos basta cualquier respuesta sin repetición. Esos $d$ pasos existen siempre por minimalidad de $h$. En cada uno, para cada lista anterior $Q$, la probabilidad condicional de elegir una etiqueta de $Q$ es a lo sumo $s/H$. En efecto, ya se excluyó el prefijo común y quedan más de $H$ opciones, incluso para una prueba vacía.

Sea $S$ la nueva lista. Cada uno de esos $d$ pasos que da una etiqueta fuera de $Q$ aumenta $|S\setminus Q|$ en uno. Iterando la esperanza condicional en dichos pasos se obtiene
$$
 \mathbb E\,2^{-|S\setminus Q|}\le \rho^d,\qquad
 \rho=(1+s/H)/2,\qquad \rho^d=O(n^{-4}).
$$
La última estimación usa $ds/H=o(1)$. Por tanto, con $i$ listas anteriores, hay una elección cuya suma de $2^{-|S\setminus Q|}$ sobre esas listas es a lo sumo $i\rho^d$. Para la colección final, una fila de fuera de las listas vence a alguna de ellas con probabilidad al menos
$$
 p\left(k-\binom{k}{2}\rho^d\right)
$$
por inclusión y exclusión, ya que vencer ambos conjuntos de una pareja tiene probabilidad $p2^{-|S\setminus Q|}$. Esta estimación se aplica ahora a cada colección fija que cumple la cota de solapamiento. Las filas exteriores son independientes. Por unión sobre las colecciones posibles obtenemos una cota de probabilidad
$$
 M^{n+ks}\exp\left[-(M-n-ks)p\left(k-\binom k2\rho^d\right)\right].
$$
Tiende a cero porque $\ln M=Ln+O(\ln n)$ y $\lambda-s\ln M\ge (L+o(1))n^{6/5}$, de modo que $k(\lambda-s\ln M)$ domina a $n\ln M$.

### Cuando $h\le d$ se cuentan también las bifurcaciones

Conservamos en $P$ todas las pruebas de los pasos bajos de las últimas $s$ rondas. En un paso alto $j$ no necesitamos conservar la prueba. En su lugar añadimos listas completas sin predecesor que coinciden con $P$ hasta $j-1$. El objetivo es que, para una fila externa, la probabilidad de vencer a alguna lista conservada sea al menos
$$
 p(h+1-o(1)). \tag{10}
$$
El sumando uno corresponde a $P$ y el error aquí debe tender a cero en términos absolutos.

Procesemos los pasos altos de $P$ desde el último al primero. En el $r$-ésimo de ellos, de índice $j$, cualquier continuación inyectiva desde $j$ después de ese mismo prefijo tiene al menos $r$ pasos altos. Una continuación con menos reduciría $h$. Generamos sucesivamente hasta $m$ listas desde $j$ conservándolas todas. En cada paso alto a partir de $j$ elegimos una etiqueta ajena a todas las listas anteriores, incluida $P$, y a la historia actual. Para una prueba no vacía, el prefijo común ya está excluido y hay a lo sumo $(1+md)s<H$ etiquetas de listas anteriores fuera del prefijo. Para la prueba vacía hay $M$ opciones antes de excluir etiquetas. En los pasos bajos basta cualquier respuesta legal. Así cada nueva lista contiene al menos $r$ etiquetas fuera de la unión de las anteriores.

* Si una lista aporta al menos $d$ etiquetas nuevas, terminamos el grupo de ese índice $j$ al añadirla. Puede elegirse de a lo sumo $M^{n-j+1}$ formas, conservando el prefijo. La probabilidad de que una fila externa la venza sin vencer ninguna lista anterior es al menos $p(1-(1+md)2^{-d})$ por la cota de unión sobre las intersecciones.
* Cada lista que aporta menos de $d$ etiquetas nuevas tiene a lo sumo
  $M^d((1+md)n+d)^n$ elecciones. Basta registrar hasta $d$ etiquetas nuevas, rellenando posiciones sobrantes, y especificar los índices de la lista en el conjunto ampliado de etiquetas ya registradas. El logaritmo de esta cota es $O(n\ln n)$.

Si el grupo termina con $m$ listas y ninguna aporta $d$ etiquetas nuevas, consideremos solo esas $m$ listas. Para una fila externa sea $Z$ el número de ellas que vence. Las diferencias entre parejas tienen al menos $r$ etiquetas por lado. Así $\mathbb EZ=mp$ y $\mathbb EZ^2\le mp(1+(m-1)2^{-r})$. Por Cauchy-Schwarz,
$$
 \Pr(Z>0)\ge\frac{mp}{1+(m-1)2^{-r}}
 \ge p\frac{m(r+1)}{m+r}\ge p(r+1-O(d^2/m)),
$$
pues $2^r\ge r+1$. Este grupo solo alcanza ya la cota requerida hasta ese índice. En los grupos que terminan con una lista de al menos $d$ etiquetas nuevas se suma el incremento de la primera viñeta. Partiendo de $P$, la pérdida acumulada en unidades de $p$ es a lo sumo $O(d^2/m)+d(1+md)2^{-d}=o(1)$, pues cada uso de Cauchy-Schwarz da una cota nueva independiente de las pérdidas anteriores. Esto demuestra (10), también para $h=0$.

### Cómo combinar las pruebas bajas con las listas

Escribamos $J$ para los índices bajos de las últimas $s$ rondas de $P$ y $t_j=|T_j|$ para $j\in J$. Estas pruebas son no vacías y disjuntas, dado que cada una se elimina de las filas activas en su paso. Para $y\in T_j$ se necesita $y\to v_i$ si $i<j$, y $v_j\to y$ salvo si $y=v_j$. Como en [la prueba para pasos pequeños](branches.md#a-list-with-many-small-steps), se prescriben al menos $\sum_{j\in J}jt_j-|J|$ orientaciones distintas. Si $y=v_a$, entonces $a\ge j$ y el otro extremo de cualquier arista prescrita desde esa fila tiene índice menor que $a$. Así, en las aristas con ambos extremos en $P$ el de índice mayor identifica la fila y esta pertenece a una sola prueba.

Fijemos todas las listas y pruebas contadas. Llamamos exterior a una fila que no pertenece a ninguna de ellas. Hay al menos $M-(1+md+s)n$ filas exteriores y sus aristas hacia las listas y pruebas son independientes entre filas y de las orientaciones prescritas. Cada $T_j$ evita el prefijo común de $n-s$ objetivos, de modo que se corta con cualquier lista en a lo sumo $s$ etiquetas.

Si una fila exterior vence a $T_j$, la marcamos para $j$ con probabilidad $2^{t_j-n}(1-1/n)$ mediante monedas independientes. La probabilidad de la marca es $p(1-1/n)$. Dos marcas para la misma fila tienen probabilidad conjunta a lo sumo $p^2$ por disjunción de las pruebas. Una marca y la victoria sobre una lista tienen probabilidad conjunta a lo sumo $2^s p^2$ por la cota de intersección. Aplicando inclusión y exclusión a las marcas y al suceso de vencer alguna lista, (10) da para cada fila exterior
$$
 \begin{aligned}
 \Pr(\text{alguna marca o alguna lista vencida})
 &\ge p(h+1-o(1))+(s-h)p(1-1/n)\\
 &\quad -s^2p^2-s(1+md)2^s p^2\\
 &\ge p(s+1-o(1)).
 \end{aligned}
$$
Para que las pruebas sean bajas, en cada una hay a lo sumo $H$ vencedores exteriores. En tal caso, dadas las orientaciones, la probabilidad de que no haya ninguna marca es al menos $n^{-sH}$. Además, nadie debe vencer ninguna lista. Por independencia entre filas, la probabilidad de estas condiciones exteriores queda acotada por
$$
 n^{sH}\exp\big(-(M-(1+md+s)n)p(s+1-o(1))\big)
 =\exp\big(-(s+1)\lambda+o(n^{3/2})\big). \tag{11}
$$
Aquí $sH\ln n=o(n^{3/2})$. La introducción de las marcas permite tratar incluso las pruebas de tamaño menor que $n$ sin suponer independencia entre listas y pruebas.

### Recuento final

Contamos $P$ de a lo sumo $M^n$ formas. En un paso bajo $j$, incluidas las orientaciones prescritas, la contribución es a lo sumo
$$
 2\sum_{t=1}^n\binom Mt 2^{-jt}
 \le 2n(eM2^{-j}/n)^n.
$$
En efecto, $M2^{-j}\ge\lambda>n$ y $(ez/t)^t$ crece para $0<t<z$. Su logaritmo, incluida la cota $2n$, es
$$
 Ln(n-j)+n\ln(e\lambda/n)+O(\ln n).
$$
En cada paso alto hay a lo sumo una lista contada con el factor $M^{n-j+1}$. El logaritmo de este factor es $Ln(n-j)+O(n+\sqrt n\ln n)$, menor o igual a la cota anterior para $n$ grande. Las demás listas cuestan en total $O(md\,n\ln n)=o(n^{3/2})$ en el logaritmo. La elección de índices y tamaños de grupos, incluida la indicación de cómo termina cada grupo, tiene a lo sumo $2^s(2m)^d$ posibilidades. Basta contar los datos que tienen las propiedades usadas en las estimaciones. La unión sobre datos fijos cubre también las decisiones tomadas con pleno conocimiento del torneo.

Juntando estos factores con (11), el logaritmo de la probabilidad de este caso es a lo sumo
$$
 Ln^2-\sum_{a=0}^{s-1}(X-Lna)-\lambda+o(n^{3/2}). \tag{12}
$$
La parte explícita es decreciente en $\lambda$ en (1). Evaluémosla en $\lambda_*(n)+\delta n$. Allí $X/(Ln)=\sqrt{2n}+O(1)$, por lo que la suma de (12) difiere de $F$ en $O(n(n^{1/5}+1)^2)=o(n^{3/2})$. Por (3) obtenemos $(-\sqrt2\,\delta+o(1))n^{3/2}$. La probabilidad tiende a cero, lo que junto con el caso $h>d$ termina la demostración.

## Alcance

Queda por localizar la transición en escalas menores que $n$ para $\lambda$. Tampoco se sabe por este argumento si las dos reglas difieren dentro de esa franja. El juego admite solo pruebas sobre conjuntos de a lo sumo $n$ filas. Las exigencias probabilísticas más generales de [la nota sobre márgenes](margins.md) plantean otro problema. El resultado para torneos aleatorios no determina el orden mínimo de un torneo con $S_n$.

OpenAI Codex (GPT-6) desarrolló y redactó esta prueba bajo la dirección del autor.
