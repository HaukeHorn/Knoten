# Vier lokale Richtungen unterscheiden Verwindung von Paar-Ausrichtung

Stand: 2026-12-12. Geometrische Gegenprobe fuer die offene Vektoroption.
Kein neues Update, keine Energiefunktion der nativen Memory, keine Simulation.

Die [Gauss-Skalierungsprobe](gaussian_vector_knot_scale_2026-12-12.md)
schliesst Stabilisierung allein durch den untersuchten bilinearen Austausch
aus. Hier ist ein konkreter Unterschied, auf den eine neue Regel geprueft
werden koennte: Gleiche Seitenwinkel bedeuten nicht gleiche Verwindung.
Die bisher [selektiv ausgelesenen Richtungen](fifo_oriented_local_addresses_2026-12-11.md)
liefern noch keine vier dynamisch verbundenen Nachbarorte. Diese und die
Zuordnung zu Einheitsvektoren werden nur fuer die Gegenprobe angenommen.

## Ein Rechteck, zwei verschiedene Ausleseergebnisse

Seien $n_0,n_1,n_2,n_3\in S^2$ vier geordnet benachbarte Richtungen.
Transportiere eine Tangentenrichtung nacheinander entlang der kurzen
Grosskreisboegen. Liegt der Weg in einer offenen Hemisphaere, ist die
Drehung nach dem Schliessen bis auf Vorzeichenkonvention gleich dem
orientierten Raumwinkel $\Omega$ (modulo $2\pi$). Er laesst sich durch
sphaerische Dreiecke aus denselben vier Richtungen berechnen. Die
[Dreiecksflaechen auf dem Gitter nach Berg und Luescher](https://scixplorer.org/abs/1981NuPhB.190..412B/abstract)
geben den bekannten geometrischen Rahmen; der
[Raumwinkel pro Dreieck](https://doi.org/10.1109/TBME.1983.325207) mit
Einheitsvektoren $a,b,c$ ist

$$
2\operatorname{atan2}\big(a\cdot(b\times c),
                       1+a\cdot b+b\cdot c+c\cdot a\big).
$$

Zwei feste Praeparationen ergeben einen exakten Gegencheck. Setze
$c_0=1/\sqrt2$ und $n_j=(c_0\cos(j\pi/2),c_0\sin(j\pi/2),c_0)$.
Vergleiche den Umlauf $(n_0,n_1,n_2,n_3)$ mit
$(n_0,n_1,n_0,n_1)$. In beiden Faellen ist jedes benachbarte
Skalarprodukt $1/2$. Jeder gleich gewichtete reine Seitenpaarbeitrag
hat daher in beiden Faellen denselben Wert. Der zweite Weg laeuft
seine Kanten zurueck und hat $\Omega=0$. Beim ersten Weg liefert der
Nordpol als Hilfspunkt vier gleiche Dreiecke, zusammen

$$
\Omega=8\arctan\left(\frac{1-c_0}{1+c_0}\right)
      =8\arctan(3-2\sqrt2)\ne0.
$$

Das kontrolliert nur die vier Seitenpaare; ein nichtlokaler Kernel
sieht auch die verschiedenen Diagonalen. Bei einem Vergleich seiner
vollen Dynamik muessen solche direkten Unterschiede separat abgezogen
werden. Ein Raumwinkel ist keine zusaetzliche Zustandsvariable und
kein Nachweis einer Kraft.

## Wann der Unterschied fuer die Groesse relevant waere

Auf einem feinen Rechteck der Seitenlaenge $a$ im $i,j$-Koordinatenpaar
eines glatten Richtungsprofils $n(x)$ gilt lokal

$$
\Omega_{ij}=a^2 n\cdot(\partial_i n\times\partial_j n)+O(a^3).
$$

Das folgt aus der vorigen Dreiecksformel: Je Dreieck ist der
orientierte Flaechenbeitrag zur niedrigsten Ordnung die Haelfte
des Tangentenparallelogramms. Die beiden Beitraege addieren sich.
Daher ist $1-\cos\Omega_{ij}$ fuehrend eine halbe quadrierte Flaeche
der Ordnung $a^4$. **Nur falls** die Mikrodynamik diesem Umlauf einen
positiven Arbeitspreis gibt, kann die zugehoerige Kontinuumsenergie
einen Term proportional zu
$\int\sum_{i<j}|n\cdot(\partial_i n\times\partial_j n)|^2\,dx$ tragen.
Der Term skaliert in 3D unter $n(x)\mapsto n(x/L)$ wie $L^{-1}$ und
wirkt Schrumpfen entgegen. Fuer einen festen Koeffizienten bei
$a\to0$ braucht die Summe der diskreten Flaechenkosten eine
Normierung proportional zu $1/a$; diesen Skalentransfer muesste
die Regel tragen. Der entsprechende Term ist in der
[Skyrme-Faddeev-Referenz](https://arxiv.org/abs/hep-th/9811077)
ein Input, nicht aus diesem Auslesewert gewonnen.

**Entscheidende Gegenprobe:** Einen solchen Umlaufkontrast ausgleichen
gegen alle bereits vorhandenen Paarbeitraege und dann eine Aenderung
spaeterer lokaler Writes oder eine positive Arbeitsdifferenz
vorhersagen. Ohne diese Rueckwirkung bleibt der Winkel reine
Geometrie. Selbst ein positiver Arbeitspreis beweist noch keine
robuste Knotenbildung, keine Bindung einer separat erhaltenen
Rotationsladung und keine Quantisierung.
