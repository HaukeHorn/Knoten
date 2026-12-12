# Ein Tensorreadout ohne eigene Tensorwelle

Stand: 2026-12-07. Analytischer Test am vorhandenen
[kollektiven Dichte-/Richtungsabschluss](collective_polarized_background_2026-11-23.md).
Nur eine zusaetzliche Auswertung derselben Ablagen. Kein neuer
Read-Port in der Dynamik, keine Parametersuche und kein Ziellauf.

**Ergebnis.** Auf dem homogenen polaren Zweig besitzt eine
abklingende Vektormode ein nichtverschwindendes transversales,
spurfreies Tensorsignal. Der Tensor zeichnet die Richtungsbewegung
auf; er ist keine selbststaendige Mode. Die Gegenprobe ist konkret:
Ein Tensorbild oder ein Pol im Tensorreadout allein wuerde hier
faelschlich als Signal fuer einen neuen dynamischen Kanal zaehlen.

## Gleiche Ablage, anderes Readout

Die vorhandene Regel erzeugt einen Schritt
$D=d(x)+\epsilon Z$ aus mittlerem Drift $d$ und
standardnormalem $Z$ bei $\epsilon>0$.
Sie schreibt am neuen Ort $x+D$ Masse und Einheitsrichtung
$\widehat D=D/|D|$. Der Folgeschritt liest nur die Dichte
und die Historie der ersten Richtungsmarke. Als reines Readout
definiere an derselben Stelle eine zweite Richtungsmarke
$R_{ij}(D)=\widehat D_i\widehat D_j-\delta_{ij}/3$.
Dies ist der spurfreie Formtensor der **Schrittrichtungen**,
nicht die geometrische Kovarianz einer einzelnen Knotenbahn.

Bei einem homogenen Grundzustand mit relativer Dichte eins
ist der neue markierte Fourieranteil in der Linearisierung

$$
\delta Q_{ij,n+1}
= \mathbb E[R_{ij}(D)e^{-i\mathbf k\cdot D}]\,\delta s_n
+ \epsilon^{-2}\mathbb E[(D-d)_\ell R_{ij}(D)e^{-i\mathbf k\cdot D}]
\,\delta d_{\ell,n}.
$$

$\delta s_n$ ist die Dichtevariation am Abgangsort, $\delta d_n$
die Driftvariation. Der zweite Term ist die Ableitung nach
dem Gaussmittel, also inklusive des Schreibens am neuen Ort.
Um einen isotropen Grundzustand verschwindet die transversale
spurfreie Projektion dieses Ausdrucks: Die Eingaben sind
Skalar und Vektor, wie im [Tensor-Vortest](shared_memory_einstein_gate_2026-12-07.md).

## Explizite Fehlpositivkontrolle am polaren Zweig

Setze $d=a e_z$, $a>0$, und $\mathbf k=k e_x$.
Eine kleine Driftvariation entlang $e_y$ ist ausserhalb
der Ebene von $d$ und $\mathbf k$. Die Komponente $Q_{zy}$
liegt im transversalen spurfreien Raum fuer jedes $k\ne0$.
Sei $S(a)=\mathbb E[(D_z^2-D_y^2)/|D|^2]$. Fuer $k=0$ ist
die mittlere Marke gleich
$S(a)(e_z e_z^\top-I/3)$. Mit
$|D|^{-2}=\int_0^\infty e^{-t|D|^2}\,dt$ und der
verschobenen Gaussintegration ergibt sich

$$
S(a)=a^2\int_0^\infty (1+2\epsilon^2t)^{-7/2}
\exp[-a^2t/(1+2\epsilon^2t)]\,dt>0 .
$$

Das folgt, weil die gekippte Gaussverteilung gleiche
Varianzen in $z$ und $y$ hat und nur ihr Mittel in $z$
verschoben ist. Eine kleine Drehung von $d$ um
$\delta d_y/a$ gibt daher bei $k=0$ den
Readout-Gain $\partial_{d_y}\mathbb E[R_{zy}]=S(a)/a$.
Auch fuer $k\ne0$ bleibt er strikt positiv. Die
Gauss-Score-Ableitung ist dann

$$
\partial_{d_y}\mathbb E[R_{zy}e^{-ik D_x}]
=a\int_0^\infty A(t)^{-7/2}
\exp[-a^2t/A(t)-\epsilon^2 k^2/(2A(t))]\,dt,\qquad
A(t)=1+2\epsilon^2t .
$$

Der zusaetzliche Exponentialfaktor stammt aus der
unabhaengigen, weiterhin zentrierten $D_x$-Komponente
der gekippten Gaussverteilung.

Zu dieser Variation gibt es bereits einen exakten linearen
[Richtungszweig](collective_polarized_full_branch_2026-11-23.md#2-richtungsmoden-und-instabiler-winkelbereich).
Wegen der Spiegelung $D_y\mapsto-D_y$ koppelt er nicht an
die Dichte oder die anderen beiden Driftkomponenten. Sein
diskreter Multiplikator loest $z=g(k)P_v(z)T_{yy}(k)$ mit
$T_{yy}(k)=\epsilon^{-2}\mathbb E[D_y^2 e^{-ikD_x}/|D|]$,
normiertem nichtnegativem Altersfilter $P_v(z)=\sum_j\omega_j z^{-j}$
und $g(k)=g_0e^{-\sigma_v^2 k^2/2}$.
Am polaren Fixpunkt gilt $g_0 T_{yy}(0)=1$.
Die einfache Wurzel bei eins setzt sich reell und gerade fort.
Mit $\ell_v=\sum_j j\omega_j$ folgt

$$
z(k)=1-\frac{\sigma_v^2+
g_0\epsilon^{-2}\mathbb E[D_y^2D_x^2/|D|]}{2(1+\ell_v)}\,k^2+O(k^4).
$$

Der Koeffizient vor $-k^2$ ist strikt positiv. Damit zeigt
der Tensorreadout auf dieser Mode reine Diffusionsdaempfung,
keine propagierende Tensorpolarisation. Nichtnoetig und nicht
behauptet ist die Stabilitaet des vollen polaren Hintergrunds.

## Kein neuer Pol durch einen weiteren Archivwert

Schreibe $X_n$ fuer alle gelesenen Skalar- und Vektoralter
und $Y_n$ fuer nachtraeglich mitgefuehrte Tensoralter. Der
linearisierte Update hat die Blockform

$$
X_{n+1}=A X_n,\qquad Y_{n+1}=S Y_n+C X_n .
$$

$S$ ist bei endlichem Archiv die nilpotente Altersverschiebung,
ohne Transportschritt fuer alte Marken. Folglich hat der
angeregte Tensorreadout nur Pole der vorhandenen Dynamik,
gegebenenfalls ergaenzt um kurze Archivtransienten. Bei
geometrisch gewichteter passiver Auswertung ist ein
reiner Startfehler des Archivs exponentiell klein.
Eine in $X$ nicht sichtbare Tensorvariation kann bei gleichem
$X_0$ zu keiner neuen Ablageantwort fuehren. Das ist die
konkrete Wiedereroeffnungsprobe: Im dynamischen Kandidaten
eine Quadrupol-Praeparation bei gleicher Dichte und erster
Richtung ableiten, und zeigen, dass sie danach selbst
weitere Updates beeinflusst.

[Peshkov et al., Abschnitt 3.3](https://arxiv.org/abs/1404.3275)
unterscheiden in 2D aktiver Materie bereits eine von der
polaren Ordnung mitbestimmte zweite Winkelharmonische von
einer eigenen nematischen Ordnungsvariable. Deren
Ausrichtungsregeln sind dort Mikrodynamik. Die Rechnung
hier testet die vorhandene Gauss-Ablage in 3D und
uebernimmt keine solche Regel. Ein Aufbau mit
inhomogenen Historien, zusaetzlicher Richtungsdynamik
oder einem kollektiven Tensor ist nicht ausgeschlossen.
Auch ein eigenstaendiger Tensor muesste noch den
[gemeinsamen Quelltest](einstein_common_source_benchmark_2026-12-07.md)
bestehen.
