# Formuebertragung zwischen zwei FIFO-Spuren bei gleichem erstem Write

Stand: 2026-12-07. Analytischer Anschluss an die
[lokale Formrueckwirkung](fifo_shape_scalar_pooling_2026-12-07.md).
Benutzt den vorhandenen [synchronen Paarvergleich](../../src/emergenz_knoten/reciprocal_nodes.py):
zwei getrennte Historien und ihr direkter Kreuzread sind gesetzt.
Keine Herleitung aus einem einzigen FIFO und kein Zieltrajektorienlauf.

**Ergebnis.** Eine A-Drehung laesst bei geeigneter Praeparation
die Kraft und die gesamte Verteilung beider ersten Writes
unveraendert. Trotzdem unterscheidet B die Formen beim zweiten
Write: Ein exakt berechenbarer transversaler Korrelationskontrast
ist proportional zur Differenz der alten Formtensoren von A.
Er bleibt bei beliebig kleiner, positiver Gaussinnovation in B
und endlichem Abstand nicht null. Das ist Formuebertragung,
keine Aussage ueber dauerhaft bestehende Traeger oder Tensorwellen.

## Gleiche erste Bewegung als Kontrolle

Setze A's Kopf und gewichteten Schwerpunkt in den Ursprung und
B's Kopf auf die $x$-Achse. Drei alte A-Ablagen liegen wie im
[geschlossenen Kraftdreieck](fifo_shape_scalar_pooling_2026-12-07.md#gleiche-ausgangskraft-andere-lokale-rueckwirkung)
auf demselben Radius $a$ in der $(y,z)$-Ebene, mit
$\sum_{j=1}^3 w_j r_j=0$. Das native geometrische Gewicht
erlaubt diese Praeparation bei $q+q^2>1$. Alle uebrigen
A-Ablagen liegen im Ursprung, insbesondere der aelteste
Slot bei $H\ge5$. B's Historie ist fuer beide Arme dieselbe
und liegt auf der Verbindungsachse. Im zweiten Arm ist
nur A's altes Dreieck um 90 Grad um die Achse gedreht.
Schreibe $M^{(b)}=\sum_{j=1}^3w_j r_j^{(b)}r_j^{(b)\top}$
fuer die unnormierten Formtensoren und
$\Delta M=M^{(1)}-M^{(2)}\ne0$.

Der eigene radiale Readout am A-Kopf ist fuer beide Arme null;
der reziproke Readout von B auf A ist identisch. Fuer B haben
alle drei rotierten Quellen jeweils denselben Abstand von
seinem Kopf. Der transversale Beitrag verschwindet wegen
des geschlossenen Dreiecks; die axiale Kraft ist gleich.
Folglich haben $(A_1,B_1)$ in beiden Armen dieselbe
Verteilung, bei gemeinsam gekoppelten Innovationen sogar
dieselben Realisierungen. Das gilt auch fuer den
einseitigen Read A nach B. Der Unterschied ist bis hierhin
nicht durch die erste Transportantwort erklaerbar.

## Der zweite Write verraet die Form

Nimm als effektiven Kreuzkernel ein einzelnes
$G_\sigma(r)=e^{-|r|^2/(2\sigma^2)}$ mit Drift
$-\chi\nabla\Phi$ und $\chi\ne0$. Der zweite Read sieht
dieselbe neue Ablage $A_1$ in beiden Armen. Die drei
unterschiedlichen alten Orte sind noch im FIFO und ihre
Gewichte sind mit $q$ multipliziert. Schreibe
$\Delta\Phi(x)=\sum_{j=1}^3w_j[G_\sigma(x-r_j^{(1)})-
G_\sigma(x-r_j^{(2)})]$. Dann ist bei gematchten Innovationen
der **exakte** Kontrast im zweiten B-Write

$$
B_2^{(1)}-B_2^{(2)}=-\chi q\nabla\Delta\Phi(B_1).
$$

In der Querebene sei $V=(B_1)_\perp$ und
$W=(B_2-B_1)_\perp$. Wegen der gemeinsamen axialen Anfangsdrift
hat $V$ Mittel null. Bei unabhaengigen isotropen Innovationen
der Amplitude $\varepsilon_B>0$ gilt
$B_1\sim\mathcal N(r e_x,\varepsilon_B^2 I_3)$, mit demselben
axialen Mittel $r$ in beiden Armen. Der Kontrast von
$C=\mathbb E[WV^\top]$ ist per Gauss-Integration durch Teile
([Stein, Lemma 2](https://www.stat.yale.edu/~hz68/619/Stein-1981.pdf))
gleich $-\chi q\varepsilon_B^2\mathbb E[\nabla_\perp^2\Delta\Phi(B_1)]$.
Die Gauss-Mittelung ersetzt $\sigma^2$ durch
$s^2=\sigma^2+\varepsilon_B^2$ und multipliziert mit
$(\sigma^2/s^2)^{3/2}$. Am axialen Auswertungspunkt
sind wieder alle drei radialen Faktoren gleich; die isotropen
Hesse-Terme heben sich im Kontrast auf. Damit

$$
C^{(1)}-C^{(2)}
=-\chi q\varepsilon_B^2
\left(\frac{\sigma^2}{s^2}\right)^{3/2}
\frac{e^{-(r^2+a^2)/(2s^2)}}{s^4}\,(\Delta M)_\perp .
$$

Der Kontrast ist spurfrei und nicht null. Die drei juengsten
Orte von B enthalten $V$ und $W$, weil $B_0$ auf der Achse
liegt. Es braucht keinen nachtraeglich ausgewaehlten Querimpuls
und keine Beobachtung von A nach der Praeparation. Wird die Kreuzkopplung
abgeschaltet, bleibt die ganze B-Historie in beiden Armen
identisch verteilt. Im Grenzfall $\varepsilon_B=0$ ist
der definierte stochastische Kontrast null, weil die
Querbewegung in diesem Aufbau nicht angeregt wird.

Die [feste Zwei-Schritt-Kontrolle](../../tests/test_reciprocal_nodes.py)
prueft den punktweisen Kontrast und das Altern der drei
Marken am tatsaechlichen Paar-Update mit festen synthetischen
Innovationen, nicht an einer Zielbahn. Die Kovarianzformel
ist die analytische Aussage fuer Gaussinnovationen.

## Was damit entschieden ist

Die volle individuelle Spur kann in einem gesetzten Paar
ihre Form in einer B-eigenen Zweischritt-Observable
hinterlassen. Der Effekt veraendert die B-Ablagen, nicht
nur die Darstellung des A-Formtensors. Der
[Verschwindetest fuer die isotrop gepoolte Dichte](fifo_shape_scalar_pooling_2026-12-07.md)
bleibt davon unberuehrt: Das feste Paar hat eine Relation
zwischen Sender und Empfaenger, und seine lokalen
Orientierungen wurden vorbereitet. Weder die Relation noch
die Kohaerenz zweier stabiler Kerne folgen aus dem Einzel-FIFO.
Der Kontrast ist kurzreichweitig und liefert weder einen
masselosen Tensorpol noch eine Gravitationsquelle.
