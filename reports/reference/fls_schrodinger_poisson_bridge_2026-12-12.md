# Ein gemeinsamer Schroedinger-Poisson-Grenzfall als Referenz

Stand: 2026-12-12. Klassische Vergleichsdynamik, keine neue
Grundregel und kein Nachweis fuer native Memory-Emergenz.

Im [masselosen Friedberg--Lee--Sirlin-Vergleich](fls_carrier_common_source_2026-12-11.md)
gibt dieselbe Kopplung im schwach gebundenen Grenzfall eine
Schroedinger-artige Amplitude und ihr Newton-artiges Potential.
Die Gleichungsgrenze allein ist eine formale Zeitnaeherung.
Fuer stationaere radiale Kerne laesst sie sich durch eine
exakte lokale Fortsetzung der Choquard-Loesung absichern.
Die Amplitude bleibt ein klassisches Feld.

## Ein gemeinsamer Satz von Gleichungen

Bezeichne die Ruhefrequenz mit $m=\sqrt g\,v$, den reellen
Vermittler mit $s$ und das zweikomponentige Traegerfeld in
komplexer Schreibweise mit $u$. In Einheiten mit Wellengeschwindigkeit
eins lautet der unveraenderte klassische Vergleich

$$
(\partial_t^2-\Delta)u=-g s^2 u,\qquad
(\partial_t^2-\Delta)s=-2gs|u|^2,\qquad s\to v>0 .
$$

Setze $X=\varepsilon m x$, $T=\varepsilon^2mt$ und

$$
u=\frac{v\varepsilon^2}{\sqrt2}e^{-imt}\Psi(T,X),\qquad
s=v(1+\varepsilon^2\phi(T,X)).
$$

Direktes Einsetzen liefert **exakt**, mit Ableitungen in $X,T$,

$$
\begin{aligned}
i\partial_T\Psi&=-\tfrac12\Delta_X\Psi+\phi\Psi
                  +\tfrac{\varepsilon^2}{2}(\partial_T^2\Psi+\phi^2\Psi),\\
\Delta_X\phi&=|\Psi|^2+
               \varepsilon^2(\partial_T^2\phi+\phi|\Psi|^2).
\end{aligned}
$$

Bei langsamem, entsprechend vorbereitetem Feld (keine
unabhaengige schnelle einlaufende Welle) sind die fuehrenden
Gleichungen Schroedinger--Poisson. Das ist eine Aussage ueber
die Gleichung und ueber Residuen fuer glatte langsame
Ansaetze, kein Konvergenzsatz beliebiger Anfangswertprobleme.
Eliminieren des vollen Vermittlers ist retardiert; die
instantane Poisson-Gleichung ist erst der langsame Grenzfall.

In den urspruenglichen Koordinaten seien
$\psi=\sqrt{2m}\,e^{imt}u$ und $\Phi=(s-v)/v$. Dann ist
$m\Phi$ der fuehrende Potentialterm in der
Amplitudengleichung und $\Delta\Phi=(m/v^2)|\psi|^2$ die
fuehrende Quellgleichung. Interpretiert man
$m|\psi|^2$ als fuehrende Energiedichte des langsam
rotierenden Traegerfelds, ist der **eine** Newton-artige
Koeffizient $G_*=1/(4\pi v^2)$. Es wird weder im
Phasen- noch im Quellterm ein eigener Faktor angepasst.

## Stationaerer Kern: Der Grenzfall ist nicht nur formal

Sei $\omega=m\sqrt{1-\varepsilon^2}$ und
$\Psi=e^{i(1-\omega/m)T/\varepsilon^2} f(X)$.
Fuer einen zeitunabhaengigen Vermittler und reelles radiales
$f$ folgt das exakte Profilproblem

$$
(-\Delta+1+2\phi+\varepsilon^2\phi^2)f=0,\qquad
\Delta\phi=(1+\varepsilon^2\phi)f^2,\quad \phi\to0 .
$$

Hier und im Folgenden bezeichnet $\Delta$ die Ableitung in
$X$. [Nugaev und Smolyakov, Anhang D](https://arxiv.org/abs/1605.02056)
geben eine gleichwertige schwache FLS-Profilschreibweise
und den fuehrenden Wick--Cutkosky-Vergleich. Zur lokalen
Existenz mit Fehlerordnung setze $N=(-\Delta)^{-1}$ mit
Kern $1/(4\pi|X|)$ und $\delta=\varepsilon^2$:

1. Fuer $f\in H^2_{\rm rad}(\mathbb R^3)$ ist $f^2$ in
   $L^1\cap L^\infty$. Der Operator $N(f^2\,\cdot)$ ist
   auf $C_0$ beschraenkt; die Nahzone des Coulomb-Kerns ist
   integrierbar, die Fernzone beschraenkt. Daher ist
   $\phi=-(I+\delta N(f^2\,\cdot))^{-1}N(f^2)$ nahe
   $\delta=0$ glatt in $\delta,f$.
2. Bei $\delta=0$ bleibt
   $(-\Delta+1)f-2N(f^2)f=0$. Das hat den positiven radialen
   Choquard-Grundzustand $f_0$. Dessen reelle Linearisierung
   hat nach [Lenzmann, Theorem 4](https://msp.org/apde/2009/2-1/apde-v2-n1-p01-p.pdf)
   nur die Translationsnullmoden, keine radiale Nullmode.
   Die Normierung laesst sich durch eine konstante
   Amplitudenskalierung an jene des Satzes anpassen.
3. Die Linearisierung ist $-\Delta+1$ plus kompakte Terme
   von $H^2$ nach $L^2$: Ein abklingendes Potential und der
   Integraloperator mit Kern proportional zu
   $f_0(X)f_0(Y)/|X-Y|$. Letzterer ist quadratintegrierbar,
   da $f_0$ beschraenkt und in $L^2$ ist. Damit ist die
   radiale Linearisierung invertierbar. Der implizite
   Funktionensatz liefert echte FLS-Profile fuer kleine
   positive $\delta$, mit
   $f=f_0+O(\delta)$ in $H^2$ und
   $\phi=-N(f_0^2)+O(\delta)$ in $C_0$.

Der radiale Kern ist lokal positiv: Auf jedem festen Kernball
folgt dies aus der gleichmaessigen Naehe zu $f_0$. Ausserhalb
eines hinreichend grossen Balls ist der Koeffizient in
$(-\Delta+1+2\phi+\delta\phi^2)f=0$ gleichmaessig positiv;
das Maximumprinzip zusammen mit $f\to0$ verhindert dort
einen Vorzeichenwechsel. Der Vermittler hat endliche
Gradientenenergie, weil $(1+\delta\phi)f^2$ auch in $L^{6/5}$
liegt und somit eine Newton-Loesung mit Gradient in $L^2$
liefert. Die Quelle unterscheidet sich um $O(\delta)$ in
$L^{6/5}$ von $f_0^2$; dieselbe Newton-Abschatzung gibt
$\nabla(\phi-\phi_0)=O(\delta)$ in $L^2$. Die Ladung geht
wie $\varepsilon$ gegen null und der charakteristische
Kernradius skaliert wie $(\varepsilon m)^{-1}$.

Die fuehrende Bindung ist ebenfalls bestimmt. Mit
$Q_+=2\omega\int |u|^2dx$ (Betrag der internen Ladung) und
$A=\int|\nabla f_0|^2dX$ ergibt die volle Energiebilanz

$$
E-mQ_+=
\frac{v^2}{m}\varepsilon^3
\left(\tfrac12A+\tfrac12\int \phi_0 f_0^2\,dX\right)
+O(\varepsilon^5),\qquad \phi_0=-N(f_0^2).
$$

Die Gradientenenergie des Vermittlers kombiniert sich mit
dem Wechselwirkungsterm zu dessen halbem Wert. Die
massenerhaltende Skalierung des Choquard-Grundzustands gibt
$\int\phi_0 f_0^2=-2A$; der fuehrende Koeffizient ist also
$-A/2<0$. Das beweist Bindung relativ zum freien
Ruheenergievergleich, keine vollstaendige orbitale Stabilitaet,
Formation oder Zweitraeger-Loesung.

## Was der Grenzfall nicht zeigt

[Giulini und Grossardt](https://doi.org/10.1088/0264-9381/29/21/215010)
erhalten dieselbe Gleichungsform aus einer **anderen** gesetzten
Theorie, mit Einstein-Gleichungen bereits im Input. Im FLS-Fall
koppelt das Feld im vollen Modell nicht universell an
Energiefluss; der [Puls-Gegencheck](fls_carrier_common_source_2026-12-11.md)
bleibt negativ. Und das klassische Amplitudenfeld auf dem
Ortsraum ist keine Vielteilchen-Wellenfunktion: Aus dem
Grenzwert folgt weder die Born-Regel noch der
[Bell-Paartest](fifo_4d_axis_bell_threshold_2026-12-12.md).
Zur Unterscheidung zwischen klassischer/semiklassischer
Schroedinger--Newton-Form und quantisierter Zweiteilchenkopplung
siehe [Bahrami et al.](https://doi.org/10.1088/1367-2630/16/11/115007).
Die Rechnung liefert einen gemeinsamen kontrollierbaren
Referenzpunkt, keinen Beleg fuer eine Vereinheitlichung
oder eine Ableitung der beiden Felder aus FIFO.

Der [Paartest im vollen Feldmodell](fls_pair_force_2026-12-12.md)
prueft den gleichen Koeffizienten unabhaengig am Feldstress,
ohne eine Zweitraegerbahn aus dem Grenzfall zu uebernehmen.
