# Vom 720-Grad-Umlauf zu einem testbaren Zweiersignal

Stand: 2026-12-11. Algebraischer Referenzvergleich, keine neue native
Messregel, Grunddynamik oder Zieltrajektorie.

Die [4D-FIFO-Referenz](../../docs/reference/fifo_4d_spin_projection.md)
liefert ein Vorzeichen nach 360 Grad, aber noch keine Quantenkopplung.
Hier gibt es einen trennenden Test: Koennten zwei unabhaengige
Zweiglabels am selben Speicher je eine andere reelle Achse kohaerent
steuern, so waere mit vier lokalen Operationen eine gemeinsame
Phase moeglich. Blosse Wartezeiten des vorhandenen FIFO genuegen
dafuer nicht.

## Was die vorhandene Regel tatsaechlich schaltet

Der volle Speicher ist vier Alter mal vier interne Komponenten.
Ein Schritt $F$ ist der vorzeichenbehaftete Altersshift, also
$F=S\otimes I_4$ mit $F^4=-I_{16}$ und $F^8=I_{16}$.
Die drei antisymmetrischen Generatoren $J_x,J_y,J_z$ der
[4D-Implementierung](../../experiments/current/reference/fifo_4d_spin_projection.py)
wirken auf die internen Komponenten. Die gemeinsam auf alle Alter
angewandten Matrizen $I_4\otimes J_i$ sind Symmetrien von $F$.
Sie werden dadurch nicht zu schaltbaren Achsen des Updates. Keine
Potenz von $F$ liefert eine dieser Operationen: Sie verschiebt
die Alter oder multipliziert den ganzen Speicher mit einem
Vorzeichen, aendert aber keine innere Koordinatenrichtung.

Auch in einer gesetzten Quantenlesart bleibt eine gemeinsame
Wartezeit ein Nullvergleich. Duerfen A und B einzeln nur zwischen
Potenzen desselben $F$ waehlen, sind alle bedingten Busoperationen
gemeinsam diagonalisierbar. In jedem Eigenraum von $F$ resultiert
eine Produktoperation auf A und B. Nach Ausspuren des Speichers
bleibt die Mischung dieser Produktoperationen mit den Gewichten
der Eigenraeume. Starten A, B und Speicher unkorreliert,
entsteht keine Verschraenkung, auch nicht durch mehr Runden. Das beweist nichts
ueber andere Kopplungen oder einen Eingang, der vom gemeinsamen
Paarlabel abhaengt; letzterer waere nicht mehr der lokale Test.

## Positivvergleich ohne direkten A-B-Term

Die **zusaetzlich gesetzten** Operationen sind: A kann bedingt auf
sein Label $a\in\{0,1\}$ die Achse $J_x$ anwenden und zuruecknehmen;
B entsprechend $J_z$ mit Label $b$. Beide Operationen benutzen
denselben Speicher. Die Generatoren entsprechen 180-Grad-Drehungen
im Rahmenreadout, sind rein reell und erfuellen
$J_i^{-1}=-J_i$ und $J_xJ_z=-J_zJ_x$. Daher ergibt die
Schleife im Zweig $(a,b)$

$$
C(a,b)=J_x^aJ_z^bJ_x^{-a}J_z^{-b}=(-1)^{ab}I_4 .
$$

Auf allen Altersplaetzen gilt die gleiche Identitaet mit $I_{16}$.
Falls der FIFO waehrenddessen weiterlaeuft, kann sein
zweigunabhaengiger Shift aus der Schleife herausgezogen werden.
In den drei Zweigen $00,01,10$ bleibt das Vorzeichen gleich, nur
in $11$ wechselt es. Bei derselben Achse in beiden Ports ist
$C(a,b)=I$ in allen Zweigen. Der
[3D-Rahmen](fifo_4d_relative_phase_2026-11-22.md) kann die beiden
Faelle nach der Schleife nicht unterscheiden.

In der Quantenreferenz bleiben die vier Zweige koharent und das
gemeinsame Minus im Zweig $11$ multipliziert dessen Amplitude.
Der Speicher faktorisiert wieder aus, in jedem Anfangszustand:
Auf A und B wirkt allein $\operatorname{diag}(1,1,1,-1)$.
Das Prinzip eines solchen Bus-Phasengatters ist bekannt, etwa
bei [Spiller et al.](https://arxiv.org/abs/quant-ph/0509202);
hier liegt der Vergleich bei den bereits benutzten reellen
4D-Matrizen. Bei klassischen Labels und einer klassischen
Vektorablesung ist das Minus nur ein bedingtes Zustandslabel,
nicht automatisch eine interferierende Amplitude.

## Messbare Trennlinie

Starte im gesetzten Vergleich mit $|+\rangle_A|+\rangle_B$.
In der Basis der Zweiglabels liefert jeder Arm dieselben vier
Wahrscheinlichkeiten $1/4$. Erst eine komplementaere lokale
Auslese trennt sie. Mit Pauli-$X$ und $Z$ ist

$$
\mathcal W=\langle X_A Z_B\rangle+\langle Z_A X_B\rangle .
$$

Jeder separable Zustand erfuellt $\mathcal W\le1$:
Auf Produktzustaenden ist dies Cauchy--Schwarz fuer die
beiden Pauli-Komponenten pro Seite, jeweils mit Norm hoechstens
eins; dann gilt Konvexitaet. Der kohaerente Zwei-Achsen-Arm
liefert $\mathcal W=2$. Der Ein-Achsen-Arm und vollstaendig
dephasierte Zweige liefern bei gleichen Basiswahrscheinlichkeiten
$\mathcal W=0$. Auch die beiden Auslesematrizen sind reell.

Die Schranke setzt lokale Pauli-Messungen voraus, nicht nur
die Bezeichnung zweier klassischer Abfragen als $X,Z$. Die
[Bell-Gegenprobe](fifo_4d_axis_bell_threshold_2026-12-12.md)
benutzt dieselbe Schleife mit zwei Einstellungen pro Seite,
die vor Ort unabhaengig gewaehlt werden, und gibt die
Vorhersage bei schraegen Achsen an.

**Was noch aus Memory kommen muesste.** Zwei getrennt steuerbare
Ports und eine operationell definierte komplementaere Auslese.
Die Aufteilung in unabhaengig zugaengliche Teilsysteme folgt
nicht aus der Zahl vier oder der Umlaufmatrix; siehe
[Zanardi, Lidar und Lloyd](https://arxiv.org/abs/quant-ph/0308043).
Im Vergleich werden die Zweigpraeparation, die kontrollierten
Operationen und die Messregel gesetzt. Weitere 720-Grad-Bilder
oder ein besserer Basisreadout testen diese fehlenden Schritte
nicht. Die [festen Algebra- und Nulltests](../../tests/test_fifo_4d_delayed_spin.py)
benutzen die archivierten Generatoren und aendern keinen Update.

Der [Gausskraft-Gegencheck](fifo_gradient_axis_response_2026-12-11.md)
leitet zwei verschiedene antisymmetrische Reihenfolgeantworten
aus vorbereiteten Fenstern ab. Zwei solche eingefrorenen kleinen
Gradientenschritte liefern aber keine reine Phasenschleife.
