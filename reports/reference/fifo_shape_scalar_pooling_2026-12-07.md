# Die FIFO-Form wirkt lokal, bleibt aber im gemeinsamen Skalarfeld unsichtbar

Stand: 2026-12-07. Anschluss an den
[passiven Orientierungstensor](collective_orientation_tensor_readout_2026-12-07.md).
Hier geht es um die **gespeicherten Orte**, nicht um den Tensor
der normierten Schrittrichtungen. Kein neuer nativer Paarkanal,
keine Zieltrajektorie.

**Ergebnis.** Ein voller FIFO reagiert auf seine Form, auch bei
gleichem Kopf, Schwerpunkt, Radius und gleicher Ausgangskraft.
Trotzdem koennen zwei isotrop gemittelte Populationen eine
unterschiedliche transversale Formmodulation und exakt dieselbe
gepoolte skalare Spur besitzen. Wenn diese Spur der einzige
gemeinsame Kanal ist, bleibt der Unterschied dort in der
homogenen Kontinuumsbeschreibung auch nach beliebig vielen
lokalen Updates unsichtbar. Einzelantwort und kollektive
Uebertragung sind verschiedene Nachweise.

## Gleiche Ausgangskraft, andere lokale Rueckwirkung

Verwende einen radialen Gausskernel $K(r)=e^{-|r|^2/(2\sigma^2)}$
und positive geometrische FIFO-Gewichte $w_j$. Der Kopf liegt
bei null. Drei aeltere Orte $r_1,r_2,r_3$ liegen in der
$(y,z)$-Ebene auf dem Radius $a>0$, alle uebrigen Orte bei null.
Waehle die drei Richtungen als geschlossenes Kraftdreieck
$\sum_{j=1}^3 w_j r_j=0$. Dies ist mit $|r_j|=a$ moeglich,
sobald $w_1<w_2+w_3$, also bei geometrischen Gewichten
mit $q+q^2>1$. Die drei Richtungen sind dann nicht kollinear.
Kopf, Schwerpunkt und die Kraft am Kopf sind null:
Die Gewichte im Kraftterm werden nur mit demselben Faktor
$K(a)$ multipliziert.

Der gewichtete, nicht normierte Formtensor
$M=\sum_{j=1}^3 w_j r_j r_j^\top$ ist in seiner Ebene anisotrop.
Waere er isotrop, waeren die drei Spalten $1,\sqrt2\,r_y/a,
\sqrt2\,r_z/a$ unter den normierten drei Gewichten orthonormal.
Die quadratische Matrix mit diesen Spalten, zeilenweise mit
der Quadratwurzel des Gewichts multipliziert, haette dann
auch orthonormale Zeilen. Deren Normen fordern drei gleiche
Gewichte, ausgeschlossen fuer $0<q<1$.

Drehe alle alten Positionen um 90 Grad um die $x$-Achse.
Masse, Kopf, Schwerpunkt und $\operatorname{tr}M$ bleiben
gleich, ebenso die Ausgangskraft. Die beiden Hesse-Matrizen
des gelesenen Potentials unterscheiden sich aber um

$$
\mathcal H^{(1)}-\mathcal H^{(2)}
=\frac{K(a)}{\sigma^4}(M^{(1)}-M^{(2)})\ne0 .
$$

Die Differenz ist transversal zu $e_x$ und spurfrei.
Ein gleicher kleiner Versatz des Kopfes samt juengstem
Eintrag veraendert die Drift bei hinreichend kleinem Versatz
in einer geeigneten transversalen Richtung unterschiedlich.
Der mitbewegte juengste Eintrag erzeugt in beiden Armen keine
Selbstkraft. Das ist eine Rueckwirkung der roh gespeicherten
Form in **derselben** Einzelregel. Die Vorbereitung behauptet
keine stabile oder spontan erreichte Bahn.

## Eine Formmodulation, die sich beim Pooling exakt aufhebt

Verteile die Anfangszentren $X$ homogen im Raum und die
Orientierungen $R\in SO(3)$ zunaechst gleichverteilt. $M_R=RMR^\top$.
Fuer einen festen Wellenvektor $k\ne0$ und eine nichtnullige
symmetrische Polarisation $Q$ mit $Qk=0$ und $\operatorname{tr}Q=0$
aendere nur die bedingte Orientierungsverteilung zu

$$
p_X(R)=1+\delta\cos(k\cdot X)\, Q:M_R
$$

relativ zum normierten Haarmass. Kleine $|\delta|$ halten
sie positiv und die Orientierungsintegration von $Q:M_R$ ist
null, da der isotrope Mittelwert von $M_R$ proportional zur
Einheitsmatrix ist. Die Zentren und die Gesamtmasse bleiben
also gleich. Die Projektion der lokalen mittleren Formaenderung
auf $Q$ ist
$\delta\cos(k\cdot X)\int (Q:M_R)^2dR$, nicht identisch null.
Tatsaechlich spannt der Rotationsorbit des von null
verschiedenen spurfreien Teils von $M$ den ganzen
spurfreien symmetrischen Raum auf.

Die gepoolte skalare Dichte setzt dagegen die Markierungen
bei $X+Rr_j$ ohne Orientierungslabel zusammen. Ihr
Unterschied in der Fourierkomponente $k$ ist, bis auf
gemeinsame Faktoren,

$$
\delta\sum_j w_j\int_{SO(3)}(Q:M_R)e^{-ik\cdot Rr_j}\,dR.
$$

Bei Linksmultiplikation $R\mapsto SR$ mit einer Drehung $S$
um $k$ bleiben Exponentialfaktor und Haarmass gleich.
Die Mittelung von $S^\top Q S$ ueber diese Drehungen ist
null. Also verschwindet das Integral **fuer jede einzelne
Altersstufe**, bei jeder Wellenlaenge, ohne
Multipolnaeherung und unabhaengig vom Lesekernel. Dasselbe
gilt bei $-k$; andere Wellenzahlen werden nicht eingesetzt.
Die Zerlegung nach der Rotation um $k$ ist auch der
[Normalmodenvergleich bei Hu und White](https://background.uchicago.edu/~whu/tamm/webversion/node4.html);
die hier konstruierte Speicherpraeparation folgt daraus nicht.

## Warum die blinde Quelle blind bleiben kann

Im Kontinuumsvergleich bleiben $X$ nur **Anfangslabels**:
Die Koepfe und Orte duerfen sich danach relativ dazu bewegen.
Nehme eine translations- und rotationsvertraegliche lokale
Selbstdynamik, etwa die native Gauss-Lesekraft mit isotropen
Innovationen. Der einzige Zugriff auf andere Historien sei
der Gradient einer Faltung mit der erwarteten gepoolten
Positionsspur. Fuer eine homogene Spur verschwindet dieser
Gradient bei einem integrablen Gausskernel.

Wenn bis zu einem Schritt keine gemeinsame Kraft wirkt, hat
die Geschichte bei Label $(X,R)$ die Verteilung der
verschobenen und gedrehten Einzelgeschichte mit Startorientierung
eins. In der Fourierformel muss man dann nur
$e^{-ik\cdot Rr_j}$ durch die bedingte Erwartung des gleichen
Ausdrucks fuer den fortentwickelten Ort ersetzen. Dieser
Faktor ist unter $R\mapsto SR$ weiterhin invariant.
Der gepoolte Unterschied bleibt null, die ungestoerte Spur
bleibt wegen der homogenen Anfangslabels raeumlich konstant,
also wirkt auch in diesem Schritt keine gemeinsame Kraft.
Induktion macht die Aussage exakt innerhalb dieses
Mittelwertmodells, selbst bei nichtlinearer Selbstdynamik.

**Entscheidung.** Die native Rueckwirkung der Form ist ein
positiver Einzelbefund, aber ihr ist hier noch kein
gemeinsamer Tensor-Transportkanal zugeordnet. Die gezielte
Wiedereroeffnung waere ein aus Memory begruendeter Kanal,
der bei gleicher gepoolter Positionsspur die einzelnen
Formen oder ihre Korrelationen weiterhin kopplungswirksam
haelt. Endliche Stichproben, nichtisotrope Hintergruende
und gezielte Nachbarreads sind nicht von diesem
Kontinuumstest abgedeckt. Es ist kein allgemeines No-go
fuer Tensorwellen und keine Herleitung des
[Einstein-Quelltests](einstein_common_source_benchmark_2026-12-07.md).
