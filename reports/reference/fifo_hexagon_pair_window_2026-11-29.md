# Kopplungsfenster und Geschwindigkeitstest fuer das FIFO-Paar

Stand: 2026-11-29. Derselbe
[Paarvergleich](fifo_hexagon_pair_2026-11-29.md):
zwei vorbereitete Sechsecke mit Radius $0.04$ im axialen
Abstand eins, halber Rotorversatz, Gauss-Breite eins und
Kopplung $g=-0.01$. Ein gekoppelter Vergleich und eine
Kontrolle mit $g=0$, ohne weitere Parameterwahl.

**Ergebnis.** Die gekoppelte Folge ueberschreitet beim
fuenften Write zuerst die Toleranz der gespeicherten
Historie. Kopierfehler am Schnitt bleiben klein, die
Rotoren weit vom Streifen und die Ereignisse getrennt.
Die ungekoppelte Kontrolle erreicht die Obergrenze
von zwoelf Writes. Ein separater algebraischer Test
zeigt zudem, dass der Write eine gemeinsame
gleichfoermige Bewegung in Relativimpuls umwandelt.
Das ist eine Schwachstelle der Schreibkarte, noch
keine Ursachenanalyse fuer den fuenften Write.

## 1. Vorab festgelegtes Fenster

- Hoechstens zwoelf Writes beider Knoten zusammen, also
  bei Alternation sechs pro Knoten.
- Vor jedem Flug: Abbruch bei einem Unterschied der
  beiden anstehenden Schnittzeiten kleiner als
  einem Zehntel der isolierten Rotorperiode.
- Am Schnitt: Bei Reflexion oder Streifen gibt es
  keine Fortsetzung in dieser Referenz. Nach jedem
  zugelassenen Write muessen beide Rotoren mindestens
  die Haelfte ihrer anfaenglichen kinetischen Energie
  behalten.
- Am eingehenden Schnitt: Kopier- und Historienfehler
  je hoechstens $0.004$, also zehn Prozent des Abstands
  benachbarter Schreibpunkte auf dem Referenzsechseck.
  Ein zugelassener Write, der die Toleranz verletzt,
  wird noch protokolliert; danach folgt kein Flug.

Der Kopierfehler ist $\|b-y_2\|$, weil der
neu geschriebene Ort $x+(b-y_2)$ ist.
Der Historienfehler ist dagegen
$\max_j\|y_{j,n}-x_{n-1-j}\|$. Die Schreiber
haben getrennte lokale Schreibindizes $n$.
Wir speichern die vergangenen **tatsaechlichen**
Kopfpositionen, nicht die vorhandenen Registerwerte.
Die Vorgeschichte vor dem Start stammt aus den
isoliert vorbereiteten Sechsecken. Beide
Fehler werden in demselben Inertialsystem
ausgewertet, nicht nach Einzelanpassung jeder alten
Position.

## 2. Welche Toleranz zuerst verletzt wird

| Write | Schreiber | Zeit | $\|b-y_2\|$ | Historienfehler | Kumulativer $\Delta P_{A,z}$ |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1 | B | $0.261799$ | $0.00006916$ | $0.00007045$ | $0.00158690$ |
| 2 | A | $0.785398$ | $0.00057246$ | $0.00065654$ | $0.00475957$ |
| 3 | B | $1.309003$ | $0.00070903$ | $0.00154277$ | $0.00793366$ |
| 4 | A | $1.832587$ | $0.00020938$ | $0.00270839$ | $0.01110621$ |
| 5 | B | $2.356223$ | $0.00048534$ | $0.00411562$ | $0.01428041$ |

Das gekoppelte Fenster enthaelt vier Writes ohne
Verletzung und einen terminalen Write, der nur die
Historientoleranz ueberschreitet. Die kleinste
Rotorenergie ist $0.455926$ bei einer Grenze von
etwa $0.227973$. Die kleinste Differenz der
anstehenden Schnittzeiten ist $0.523560$ bei
einer Grenze von etwa $0.104720$. Der numerische
Gesamtenergiefehler bleibt unter $4.5\cdot10^{-14}$.
In der ungekoppelten Kontrolle bleibt beides,
Kopier- und Historienfehler, unter $4.1\cdot10^{-13}$
ueber alle zwoelf Writes.

Die Diagnose waere allein mit dem Kopierfehler
anders ausgefallen. Der letzte Registerwert kann
gut zum Traeger passen, obwohl mindestens einer
der Registerorte die Vergangenheit bereits zu
ungenau repraesentiert. Der Energiefehler ist
eine separate Erhaltungskontrolle, keine
Intervallschranke fuer die Ortsfehler. Das
Ergebnis ist ein Test genau dieser Kopplung
und dieses vorab festgelegten Fensters, kein
allgemeiner Paar-Ausschluss.

## 3. Fuehrt eine gemeinsame Bewegung dieselbe innere Dynamik?

Der Standard-Galilei-Test gilt fuer die hier
verwendete Interpretation der Register als
materielle Koordinaten mit positiven
diagonalen Massen $\mathcal M$. Eine gemeinsame
Geschwindigkeit $v$ fuegt am selben Zeitpunkt den
Impuls $\mathcal M\mathbf1\,v$ hinzu. Im Flug
wirken nur Ortsdifferenzen und der Hamiltonian
besteht aus der entsprechenden Standardkinetik.
Am Write ist die Situation anders. Die kanonische
Karte ist $(q,p)\mapsto(Cq,C^{-T}p)$ und
$C\mathbf1=\mathbf1$. Sie erhaelt damit den
Gesamtimpuls. Damit sie auch mit dem
Geschwindigkeitswechsel kommutiert, muesste gelten

$$
C^{-T}\mathcal M\mathbf1=\mathcal M\mathbf1
\quad\Longleftrightarrow\quad
C^T\mathcal M\mathbf1=\mathcal M\mathbf1.
$$

Fuer den Kopf ist der linke Eintrag auf der
rechten Seite des Vergleichs $m_x+m_{y_0}$,
weil $x$ sowohl im unveraenderten Kopf als auch
im neuen Eintrag $x+b-y_2$ vorkommt.
Der rechte Eintrag ist $m_x$. Mit positiver
Masse am juengsten Eintrag ist das unmoeglich,
unabhaengig von den anderen positiven Massen.
Translationssymmetrie und Erhaltung ihres
Impulses sind also nicht schon Boost-Invarianz.
Zum methodischen Hintergrund diskreter
Impulserhaltung vgl.
[Marsden und West](https://doi.org/10.1017/S096249290100006X);
der konkrete Gegencheck hier folgt aus $C$.

Bei gleichen Massen $m$ und $H=3$ macht der
Write aus einem gemeinsamen Impulszusatz pro
Zeile von $mv$ den Zusatz
$mv(0,1,1,1,2)^T$. Der relative Kopf-Traeger-Impuls
erhaelt so kuenstlich $-2mv$, obwohl beide
davor gemeinsam gleichfoermig bewegt wurden.
Fuer einen Boost senkrecht zur urspruenglichen
Ebene kommt am Schnitt zusaetzlich die Arbeit
$m|v|^2$ hinzu. Ohne Kopplung von aussen muss
der Rotor diese Arbeit bezahlen. Die
[Kontrolle](../../tests/test_fifo_hexagon_pair_window.py)
prueft beide Identitaeten direkt.

Dies ist kein Beweis, dass der kuenstliche
Boost-Anteil den beobachteten Abbruch verursacht.
Die echte Paarkraft wirkt auf die Register und
kann auch die innere Bewegung genuin aendern.
Der Test liefert aber ein unabhaengiges
Guetekriterium fuer die naechste Modellstufe.

## 4. Ein konkreter Reparaturtest

Fuer einen Vergleich in Schwerpunkt- und
Relativkoordinaten sei $d=\mathcal M\mathbf1$
und $m_{\rm tot}=\mathbf1^Td$. Die Projektion

$$
C_{\rm cm}=C+\mathbf1\frac{d^T(I-C)}{m_{\rm tot}}
$$

behaelt alle relativen Ortsdifferenzen des Writes,
aber erhaelt zusaetzlich $d^Tq$. Sie wirkt als
Identitaet auf der Translation und ist invertierbar,
weil $C$ eine invertierbare Karte auf dem
Quotienten der relativen Koordinaten induziert.
Ihr kanonischer Lift kommutiert mit dem
ueblichen Boost. Auf $P=0$ stimmen die
Impulsupdates von $C$ und $C_{\rm cm}$ sogar
ueberein, weil der Zusatz in der transponierten
Karte mit dem Gesamtimpuls multipliziert wird.

Als physischer Write waere das aber nicht dieselbe
Kopie: Bei exakter Kopie und gleichen Massen wird
auch der Kopf am Schnitt um
$-(x-y_2)/(H+2)$ verschoben. Eine Reparatur
muss daher sagen, welche Vergangenheitskoordinate
tatsaechlich gespeichert wird (etwa in einem
getrennten Relativregister mit Zeitmarke).
Ein historischer Ort transformiert beim Boost mit
seiner damaligen Zeit, eine materielle Koordinate
des Registers dagegen mit seiner heutigen.
Die Formel ist eine analytische Gegenkontrolle,
keine eingesetzte neue Dynamik. Der naechste
Schritt ist, diese Kinematik vor einem
laengeren Paarlauf zu klaeren.

[Fester Fenstercode](../../experiments/current/reference/fifo_hexagon_pair_window.py)
und [Kontrollen](../../tests/test_fifo_hexagon_pair_window.py).

Der [schwerpunkterhaltende Fuenfeckvergleich](fifo_galilean_pentagon_2026-11-29.md)
laesst stattdessen den Traeger die Massebilanz ausgleichen.
Er erhaelt die Kopfposition am Schnitt; die neue
Galilei-kovariante Bahn ist jedoch quer instabil.
