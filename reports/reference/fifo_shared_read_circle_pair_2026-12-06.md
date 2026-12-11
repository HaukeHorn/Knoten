# Zwei freie Kreise mit schwach geteiltem Readout

Stand: 2026-12-06. **Phaenomenologischer Vergleich**, keine
Aenderung des nativen Ein-Schreiber-Modells und kein Ziellauf.
Anschluss an den [stabilen Einzelkreis](fifo_free_circle_continuum_2026-12-03.md).

**Ergebnis.** Zwei separat praeparierte, fuer sich stabile Kreise
lassen sich im Vergleich mit gegenseitigem Speicherreadout
zu einem gleichphasigen Paar fortsetzen. Der axiale Abstand
ist rueckstellend, der relative Umlaufwinkel dagegen instabil.
Die Existenz zweier stabiler Einzeltraeger und eine attraktive
Abstandsantwort genuegen also nicht fuer ein stabiles Paar.

## Ein ausdruecklich eingesetzter Kreuzterm

Fuer zwei Kopien $i,j\in\{A,B\}$, $i\ne j$, sei

$$
\dot x_i=-g\nabla(K*\mu_i)(x_i)
         -\gamma g\nabla(K*\mu_j)(x_i),\qquad
\dot\mu_i=\delta_{x_i}-\mu_i .
$$

Die beiden Speicher und der Kreuzterm sind Inputs des
Vergleichs; $\gamma=0$ ist das Produkt unabhaengiger Kopien.
Breiten, attraktiver Faktor $b$ und Gain $g$ des Einzelkreises
werden bei Hinzunahme der schwachen Kopplung nicht angepasst.

Seien die Kreisbahnen $R Q(\omega t)e_1\pm(D/2)e_3$ mit derselben
Phase und $D>0$. Mit $C_s=1-\cos(\omega s)$ und
$U_\ell=\int_0^\infty e^{-s}e^{-\ell R^2 C_s}\,ds$
ist das axiale Kreuzresiduum proportional zu $D N$, wobei

$$
N=-e^{-\ell_r D^2/2} U_{\ell_r}
   +b e^{-\ell_a D^2/2} U_{\ell_a}.
$$

Am Einzelkreis ist $b=A_{\ell_r}/A_{\ell_a}
<U_{\ell_r}/U_{\ell_a}$: Der Quotient mit dem zusaetzlichen
Gewicht $C_s$ ist kleiner, weil $e^{-(\ell_r-\ell_a)R^2 C_s}$
mit $C_s$ strikt faellt. Folglich hat $N$ die positive Nullstelle

$$
D_*^2=\frac{2}{\ell_r-\ell_a}
       \log\frac{U_{\ell_r}}{b U_{\ell_a}},
\qquad D_*^2=10R^2\omega^2(1+o(1)) .
$$

Bei dieser Nullstelle ist $\partial_D N>0$. Die beiden planaren
Kreisgleichungen sind bei $\gamma=0$ die des Einzelkreises.
Ihre Ableitung nach Radius und Frequenz ist invertierbar,
wie im Einzelkreisbeweis gezeigt. Zusammen mit $N=0$,
also der durch $\gamma g D$ geteilten axialen Gleichung,
liefert der lokale Umkehrsatz einen exakten gleichphasigen
Paarast fuer kleine $\gamma>0$. Radius, Frequenz und Abstand
aendern sich glatt. Erst wird $\omega>0$ klein, aber fest
gewaehlt, dann $\gamma$ klein. Keine Aussage ist uniform
fuer gleichzeitiges Verschwinden beider Parameter.

## Abstand und Phase muessen separat geprueft werden

Im mitrotierenden Rahmen setze $S=\operatorname{diag}(1,1,-1)$.
Wegen Austausch plus Spiegelung zerfaellt die Linearisierung
in die Bloecke $\delta x_j=\pm S\delta x_i$.
Die Kopplung im charakteristischen Block lautet

$$
\gamma g\int_0^\infty e^{-s}H_{s,D}
       [I\mp S Q(-\omega s)e^{-\lambda s}]\,ds ,
$$

wobei $H_{s,D}$ die Hesse-Matrix des Kernels am Abstandvektor
$R(C_s,\sin(\omega s),0)+D e_3$ ist. Auf dem Paarast steht
die jeweilige Paarfrequenz statt $\omega$. Fuer die erste
Variation in $\gamma$ werden die Kreuzterme am Basispunkt
$D_*,R,\omega$ ausgewertet.

Bei $\gamma=0$ liegen in jedem Block zwei semisimple
Nullmoden, $e_2$ (Kreisphase) und $e_3$ (axiale Translation).
Im Plusblock bleibt die gemeinsame Phase exakt neutral;
im Minusblock die gemeinsame axiale Translation. Die
erste Aufspaltung im entsprechenden zweidimensionalen
Nullraum ist deshalb dreieckig. Beim Vergleich der
beiden Bloecke heben sich die Aenderungen des Einzelterms
und der Paarfrequenz in der neutralen Spalte weg.

**Abstand.** Fuer $e_3$ betraegt die Differenz der Kreuzterme
in der axialen Zeile $2\gamma g D_*\partial_D N$.
Da $m_n=D_n'(0)\sim4\omega^2/3>0$ am Einzelkreis, ist
der neue Exponent

$$
\lambda_D=-2\gamma g D_*\partial_D N/m_n+o(\gamma)<0 .
$$

Dies ist Rueckstellung dieses Modus, nicht volle Paarstabilitaet.

**Relative Phase.** Sei $(a_r,a_t)=\partial_R\mathcal F$
der radiale Ableitungsvektor der Einzelkreisgleichungen.
Ein linker Nullvektor des planaren Blocks ist
$L=(1,-a_r/a_t)$, mit $a_r\sim4\omega^2$ und $a_t\sim2\omega$.
Aus der Determinantenableitung des Einzelkreises folgt
$L D_p'(0)e_2=-(\det D_p)'(0)/a_t\sim-4\omega^3$.
Setze

$$
V=g\int_0^\infty e^{-s}
         (H_{s,D_*}Q(-\omega s)e_2)_{\rm plane}\,ds.
$$

Wenn $\varphi_{D_*}$ der radiale Kraftfaktor auf dem
Kreuzabstand ist, konvergiert $g\varphi_{D_*}$ gegen
$(s^2-2)/6$. Der Rang-eins-Anteil der Hesse-Matrix hat
Faktor $g\varphi'(r)/r\sim1/(3R^2\omega^2)$, und
$d_s\cdot Q(-\omega s)e_2=R\sin(\omega s)$.
Damit geben die exponentiellen Altersmomente
$V_x\sim5\omega/3$, $V_y\sim2/3$ und $L V\sim\omega/3$.
Die Differenz zum exakt neutralen gemeinsamen Phasenmodus
ist $2\gamma V$. Somit gilt fuer die getrennte Phasenmode

$$
\lambda_{\rm rel}=-2\gamma\frac{L V}{L D_p'(0)e_2}
                   +o(\gamma),\qquad
\lim_{\omega\downarrow0}\omega^2
             \partial_\gamma\lambda_{\rm rel}(0)=\frac16>0 .
$$

Also waechst eine relative Phasenstoerung fuer jede
hinreichend langsame feste Basiskreisbahn und anschliessend
hinreichend kleine positive Kopplung. Andere Relativmoden
muessen fuer diesen Instabilitaetsbefund nicht entschieden
werden.

**Feste Gegenphase hilft nicht.** Fuer einen festgehaltenen
Phasenversatz $\theta\not\equiv0\pmod{2\pi}$ und gleich grosse
Kreise ersetzt $U_\ell(\theta)$ das $U_\ell$, indem im Integranden
$C_s$ zu $1-\cos(\omega s+\theta)$ wird. Fuer $\omega\to0$
geht $U_{\ell_r}(\theta)/U_{\ell_a}(\theta)$ gegen
$e^{-(\ell_r-\ell_a)R^2(1-\cos\theta)}<1$, waehrend $b\to1$.
Die axiale Kraftbilanz hat dann kein $D>0$: Der
Faktor $e^{-(\ell_r-\ell_a)D^2/2}$ verkleinert den Quotienten
weiter. Das betrifft insbesondere $\theta=\pi$ und den
Fortsetzungsversuch nahe den gewaehlten langsamen
Einzelkreisen. Der spaetere
[exakte Axialtest](fifo_coaxial_pair_phase_constraint_2026-12-11.md)
schliesst Zwischenphasen auch dann aus, wenn sie mit
$\omega$ schrumpfen. Er gilt bei festen koaxialen Zentren
auch fuer verschiedene Radien und schliesst Gegenrotation aus.

[Arbelaiz, Oza und Bush](https://doi.org/10.1103/PhysRevFluids.3.013604)
zeigen bei Walking Droplets ebenfalls die Bedeutung der
relativen Phase fuer Paarstabilitaet. Dort wirkt ein gemeinsames
angetriebenes Bad, einschliesslich einer vertikalen Aufprallphase.
Das ist nicht die hier untersuchte Umlaufphase und keine
Herleitung des eingesetzten Kreuzterms. Die
[festen Quadraturen](../../tests/test_fifo_free_circle_continuum.py)
pruefen die zwei Vorzeichen, nicht die Entstehung der
Kopplung oder die Existenz einer anderen stabilen Paarform.
