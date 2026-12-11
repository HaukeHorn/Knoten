# Kann sich derselbe Memory-Mechanismus im Raum vervielfachen?

Stand: 2026-12-11. Analytischer Architekturtest, keine neue Dynamik.

**Ergebnis.** Ein FIFO mit global beschraenktem Ablagegewicht und
raeumlich integrierbarem Kraftkernel kann nur eine beschraenkte Zahl
disjunkter Regionen ueber dasselbe Messfenster mit einer festen
lokalen Memory-Wirkung versorgen. Das gilt auch bei wechselndem
Vorzeichen oder zufaelligem Kernel, solange das unten definierte
Budget beschraenkt bleibt. Die Beschraenkung betrifft die lokale
Wirkung des nativen Readouts, nicht die Zahl geometrischer Muster.

## Ein Test ohne Kandidatengeometrie

Sei $F_n(x)$ der Memory-Term im Positionsupdate, als Feld an frei
waehlbaren Probepunkten ausgewertet. Das ist bei eingefrorener
Historie die direkte Differenz zum Update ohne Memory-Term, keine
Vorhersage fuer spaetere Bahndifferenzen. Schreibe

$$
F_n(x)=\sum_j w_{n,j}k_{n,j}(x-x_{n-j}),\qquad
C_n=\sum_j |w_{n,j}|\,\|k_{n,j}\|_1 .
$$

Hier enthaelt $k_{n,j}$ auch die Kopplungsstaerke; beim nativen
Readout ist $k_{n,j}=-\eta\nabla K$. Der Betrag in der $L^1$-Norm
ist die euklidische Vektornorm. Zeit- oder altersabhaengige
Vorzeichen, gaussfoermige Auslaeufer sowie ein gemeinsamer
zufaelliger Kernel sind erlaubt. Weder Unabhaengigkeit noch ein
bestimmter Verlauf des Schreibers sind noetig.

Seien $B_1,\ldots,B_N$ disjunkte Messgebiete gleichen Volumens $v$.
Die raeumlich gemittelte absolute Update-Wirkung ist
$A_i(n)=v^{-1}\int_{B_i}|F_n(x)|\,dx$. Dreiecksungleichung und
Translationsinvarianz des Integrals geben exakt

$$
v\sum_{i=1}^N A_i(n)\le \int |F_n(x)|\,dx\le C_n .
$$

Auf dem Torus gilt dieselbe Rechnung fuer periodisierte Kerne,
deren $L^1$-Norm nicht groesser als im offenen Raum ist. Wenn jedes
Gebiet in mindestens einem Anteil $f>0$ desselben Messfensters
$I$ eine Wirkung $A_i(n)\ge a>0$ zeigt, folgt selbst ohne gleichzeitige
Aktivitaet

$$
N f v a \le \frac1{|I|}\sum_{n\in I} C_n .
$$

Die Schranke gilt pfadweise. Bei endlichem erwarteten Budget gilt
die entsprechende Schranke fuer die erwartete Zahl der Gebiete,
die die feste Anforderung erfuellen. Ein verschwindender
Mittelwert des Kernels allein genuegt nicht: Relevant ist hier das
Budget mit Absolutbetrag. Das ist insbesondere keine Energiebilanz.
Beim Vergleich verschiedener Schrittweiten ist die Wirkung pro
Zeiteinheit zu messen: fuer Schrittweite $\Delta t$ sowohl $F_n$
als auch $C_n$ durch $\Delta t$ teilen und $a$ in diesen Einheiten festhalten.

## Was groessere Systeme aendern muessten

Bei geometrisch normiertem FIFO gilt $\sum_j |w_{n,j}|\le1$,
auch wenn der Horizont waechst. Ein fester Gausskernel mit fester
Kopplung hat endliches $C_n$, unabhaengig vom betrachteten Volumen.
Eine feste positive Dichte nachweisbarer lokaler Antworten
braucht dagegen ein mindestens mit dem Volumen wachsendes
mittleres Budget. Die [Reisezeitgrenze](fifo_single_writer_pair_range_2026-12-03.md)
gilt schon fuer zwei weit getrennte lokale Spuren. Der hiesige
Test braucht keinen Mindestabstand und betrifft stattdessen die
Vervielfachung desselben Kraftkanals.

Einen globalen Kopplungsfaktor mit dem Volumen zu vergroessern,
ist kein Erhalt der isolierten Kalibrierung. Fuer feste
Kernelform und eine zulaessige Historie mit allen Ablagen am
selben Ort $x_0$ misst eine Probe bei festem Versatz $r$ mit
$|\nabla K(r)|>0$ genau $\eta|\nabla K(r)|\sum_j w_j$.
Derselbe Faktor, der bei festen nichtnegativen Gewichten das
globale Budget vervielfacht, vergroessert also auch diese lokale
Einzelantwort. Das ist der Gegencheck zur blossen
[Volumennormierung](fifo_single_writer_critical_impulse_2026-12-03.md).

**Entscheidungskriterium:** Eine Erweiterung muss benennen, woher
die mit der Systemgroesse wachsende lokale Wirkung kommt, ohne
die isolierte Antwort umzunormieren. Verteilte Quellen mit fester
lokaler Staerke koennen die Budgetgrenze umgehen, waeren aber
neue Freiheitsgrade, solange sie nicht aus der Grundregel folgen.
Ein langreichweitiger, nicht integrierbarer Kraftkanal oder
laengere Speicherung mit wachsendem Ablagegewicht faellt ebenfalls
nicht unter die beschraenkte Annahme. Keiner dieser Auswege
beweist ein Paar, nichtklassische Korrelationen oder Gravitation.

Zum Vergleich zeigen [Erban und Haskovec, Abschnitte 3 und 6--7](https://arxiv.org/html/2510.15335v3)
kollektive Aggregation ueber eine andere Memory-Dynamik:
Viele Agenten mit internen Speichern sind schon mikroskopisch
eingesetzt. Die Cluster, nicht die verteilten Speicher, sind
dort das kollektive Ergebnis.
