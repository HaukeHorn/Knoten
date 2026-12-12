# Zwei ausgedehnte Schreibbereiche im alternierenden FIFO

Stand: 2026-12-06. Anschluss an das
[stabile Zweipunktpaar](fifo_finite_alternating_pair_2026-12-03.md).
Ein skalarer Schreiber, rauschfrei, native Altersgewichte,
keine eingesetzte Paarregel und keine Zieltrajektorie.

**Ergebnis.** Ein Doppel-Gauss-Kernel traegt einen exakten Vierzyklus
mit zwei getrennten, jeweils ausgedehnten Punktpaaren. Seine
Form ist jedoch linear instabil. Zwei Schleifen in getrennten
internen Ebenen lassen sich bei positiver Kreuzkraft auch nicht
einfach durch denselben Besuchswechsel zusammensetzen.

## Warum getrennte interne Ebenen nicht genuegen

Seien die geraden und ungeraden Writes in $C_A+E_A$ und $C_B+E_B$.
Die internen linearen Raeume sollen einen direkten Summenraum
bilden; die Achse $C_B-C_A$ liegt ausserhalb ihrer Summe. Die
Kraft habe die Form $\nabla K(d)=\phi(|d|^2)d$. Beim Write nach B
erzwingt die Achsenkomponente, dass sich alle Kreuzkoeffizienten
$\eta w_j\phi(|d_j|^2)$ zu eins summieren. Projektion auf $E_B$
entlang der Achse und von $E_A$ zeigt dann: Der neue B-Punkt ist
die gewichtete Summe der aelteren B-Punkte, ohne eigenen
Beitrag aus A. Das gilt analog fuer Writes nach A.

Sind alle Kreuzkoeffizienten nichtnegativ und der juengste
B-Koeffizient strikt positiv, so kann eine periodische lokale
Folge keine nichttriviale Form tragen. Ein Extrempunkt der
endlichen lokalen Punktmenge kann nur aus demselben Punkt
zusammengesetzt werden. Der juengste Vorgaenger muss ihm also
gleichen. Rueckwaertswiederholung erfasst die ganze Periode.
Bei orthogonalen internen Kreisbahnen mit festen Radien und
senkrechter Trennachse sind alle Kreuzabstaende gleich. Dann
folgt die Positivitaet bereits aus der Achsenbilanz, selbst
wenn derselbe Kernel bei anderen Abstaenden repulsiv wirkt.
Der Ausschluss betrifft diese getrennten Unterraeume, nicht
beliebige Schleifengeometrien.

## Gemeinsame interne Richtung erlaubt vier exakte Writes

Nimm $H=4$ und zyklisch

$$
x_0=(D/2,1),\quad x_1=(-D/2,2),\quad
x_2=(D/2,-1),\quad x_3=(-D/2,-2).
$$

A und B liegen auf getrennten vertikalen Geraden. Ihre internen
Richtungen fallen zusammen. Die zwei Kreuzabstaende haben
Quadrate $D^2+1$ und $D^2+9$, die internen Abstaende Quadrate
$4$ und $16$. Setze einmal

$$
u=\log(2)/4,\qquad D^2=\log(120/17)/u-5,\qquad
\phi(z)=e^{-uz}-(48/17)e^{-2uz}.
$$

Dies ist die Kraft eines nativen Doppel-Gauss-Potentials:
attraktive Breite $1/\sqrt{2u}$ mit Amplitude $1/(2u)$,
repulsive Breite $1/\sqrt{4u}$ mit Amplitude $(48/17)/(4u)$.
Die Kraftwerte sind exakt

$$
\phi(D^2+1)=\phi(D^2+9)=17/300=:\phi_c,\qquad
\phi(4)=-7/34,\qquad \phi(16)=7/136.
$$

Waehle $q=289/525$, $w_j=(1-q)q^j$ und
$\eta=(\phi_c(w_1+w_3))^{-1}$. Die horizontale Bilanz
$\eta\phi_c(w_1+w_3)=1$ liefert den Ortswechsel. In beiden
vertikalen Bilanzen bleiben die Altersstufen 1 und 3
unterschieden. Am Kopf $x_0$ ist der naechste vertikale Wert
$-2\eta\phi_c(w_1-w_3)-2\eta w_2\phi(4)=2$;
am Kopf $x_1$ ist er
$\eta\phi_c(w_1-w_3)-4\eta w_2\phi(16)=-1$.
Die beiden weiteren Writes folgen durch Spiegelung.
Der Beleg ist eine exakte Kraftbilanz, keine Anpassung aus
simulierten Bahnwerten. Die interne Kraft muss hier auf der
kleineren Seite repulsiv und auf der groesseren attraktiv sein.

## Die Formstoerung waechst

Sei $T$ der native FIFO-Schritt, $R$ die Spiegelung der
vertikalen Koordinate in jedem Slot. $RT^2$ fixiert die
vorbereitete Historie und $(RT^2)^2=T^4$. Dies ist eine
[relative Rueckkehr](https://doi.org/10.1017/S0143385701001298),
keine zusaetzliche Regel. Fuer Kopfphase $i$, Alter $j$ und
$d=x_i-x_{i-j}$ ist der Kraftblock

$$
B_{i,j}=\eta w_j\big[\phi(|d|^2)I+
                       2\phi'(|d|^2)dd^\top\big].
$$

Die oberste Zeile des nativen Ableitungsoperators $M_i$ hat
Bloecke $I-\sum_j B_{i,j},B_{i,1},B_{i,2},B_{i,3}$; darunter
verschiebt die Historie. Fuer den ebenen $8\times8$-Block
$J=R M_1 M_0$ ergibt die Intervallauswertung der
[festen Kontrollrechnung](../../tests/test_fifo_alternating_dimers.py)

$$
182<\operatorname{tr}(J^2)<184 .
$$

Waeren alle Multiplikatoren von $J$ hoechstens eins im Betrag,
waere $|\operatorname{tr}(J^2)|\le8$. Tatsaechlich ist
$\rho(J)\ge\sqrt{|\operatorname{tr}(J^2)|/8}>4.7$.
Die 4-Schritt-Bahn ist daher auch nach Abzug starrer
Symmetrien instabil. Das bleibt wahr, wenn die Ebene in einen
groesseren Raum eingebettet wird: Die ebenen Variationen bilden
einen invarianten Block.

Der Zeuge trennt **Existenz und Stabilitaet**: Ausgedehnte,
getrennte Wechselbereiche sind ohne Extra-Kopplung moeglich,
aber sie zeigen hier keine langlebigen Traeger mit getrennt
praeparierbarer innerer Dynamik. Der Stabilitaetsausschluss gilt fuer diesen
Vierzyklus, nicht fuer alle gemeinsamen internen Richtungen
oder jeden signierten Kernel. Der reine Besuchswechsel liefert
weiterhin keinen unabhaengigen lokalen Erneuerungskanal.
