# Gleiche Orte, verschiedene Drehantwort aus dem Richtungsspeicher

Stand: 2026-12-11. Vorbereitete Historien, analytischer Grenztest und
feste Readout-Kontrollen. Keine neue Grunddynamik, keine Zielbahn.

Der [skalare Vergleich](fifo_gradient_axis_response_2026-12-11.md)
lieferte Drehanteile nur als Differenz zweier Reihenfolgen. Im
vorhandenen orientierten Kanal sind zwei orthogonale Antworten
schon je in einem linearen Kopfschritt moeglich: Die Historien
besuchen dieselben Punkte gleich oft; nur ihre gerichteten
Uebergaenge unterscheiden sich. Das gilt im gleichgewichteten
Periodenmittel, dem kontrollierten Grenzfall langer geometrischer
Historien. Ein Schreiber kann zwischen diesen Antworten nicht
durch wenige neue Ablagen am gleichen Probeort umschalten.

## Eine gerichtete Ablagefolge, keine Bewegungsloesung

Setze die Kernelbreiten und den Radius auf eins. Die vorbereiteten
Punkte liegen bei $V=\{\pm e_1,\ldots,\pm e_4\}$ in vier
**Ortskomponenten des Modells**. Sei $J$ entweder $J_z$ oder $J_x$
aus der [4D-Referenz](../../experiments/current/reference/fifo_4d_spin_projection.py).
Fuer jedes $v\in V$ werden drei gerichtete Kanten notiert:

$$
v\longrightarrow Jv,\quad v\longrightarrow Pv,\quad
v\longrightarrow -Pv .
$$

$P$ vertauscht die beiden Koordinatenebenen von $J$ als
vorzeichenlose involutive Permutation. Der Graph ist zusammenhaengend
und hat an jedem Punkt gleich viele ein- und ausgehende Kanten.
Ein Eulerumlauf schreibt damit jede der 24 Kanten genau einmal.
Die Richtung an einem Zielpunkt $v$ ist $(v-w)/\sqrt2$ mit dem
tatsaechlichen Vorgaenger $w$, denn alle Kanten verbinden orthogonale
Einheitsvektoren. Es werden keine freien Richtungen zu den Positionen
hinzuerfunden. Rueckwaertsschreiben ersetzt $J$ durch $-J$.

Im Periodenmittel ist $\mathbb E[vv^{\mathsf T}]=I/4$.
Bedingt auf das Ziel $v$ mitteln sich die beiden Transferkanten
im Vorgaenger heraus; es bleibt
$\mathbb E[w\mid v]=J^{-1}v/3=-Jv/3$. Die mittlere Richtung
und der mittlere Ort sind null. Damit verschwinden beide
Kraftbeitraege am Probeort null.

## Eine echte orthogonale Kopfableitung im Grenzfall

Fuer das skalare attraktive Potential $K(x)=-e^{-|x|^2/2}$
und das [vorhandene Alignment-Feld](../../src/emergenz_knoten/vector_memory.py)
$V(x)=\mathbb E[e^{-|x-v|^2/2}(v-w)/\sqrt2]$ folgt

$$
H(0)=hI,\quad h=\tfrac34e^{-1/2},\qquad
DV(0)=\gamma(I+J/3),\quad \gamma=\frac{e^{-1/2}}{4\sqrt2}.
$$

Beim Update $x'=x-\eta_s\nabla\Phi(x)+\eta_v V(x)$
liefert die gemeinsame Wahl $\eta_s=4/h$, $\eta_v=3/\gamma$
am selben Fixpunkt

$$
D_x x'=I-\eta_s h I+\eta_v\gamma(I+J/3)=J.
$$

Dieselbe Kalibrierung ergibt $J_x,J_z,-J_x,-J_z$ allein anhand
der vier vorbereiteten Historien. Anders als bei zwei
Gradientenschritten ist das hier die Kopfableitung selbst, nicht
eine nachtraegliche Rotationsprojektion. Die Gains sind
Konstruktionswerte fuer diese Beispielgeometrie, kein stabiler
Parameterbereich und keine Aussage ueber endliche Auslenkung.
Durch externes Austauschen der vier Historien ergibt sich
im Grenzfall auf dem Kopf die geordnete Produktableitung
$J_xJ_zJ_x^{-1}J_z^{-1}=-I$.

Fuer geometrische Gewichte $\alpha q^j$, $q=1-\alpha$,
hat Phase $j$ einer vollstaendig wiederholten Periode mit
$H=24m$ das Gewicht $\alpha q^j(1-q^H)/(1-q^{24})$.
Bei $\alpha\downarrow0$, $\alpha H\to\infty$ folgt das
gleichgewichtete Periodenmittel; dies ist ein periodischer
Spezialfall der [Abel-Mittelung](https://dlmf.nist.gov/1.15).
Bei zusaetzlichem Kopf am
Ursprung hat dessen mitbewegte Selbstablage keinen skalaren
Gradienten. Seine vektorielle Orientierungsableitung hat
Gewicht $O(\alpha)$, da sein Vorgaenger Abstand eins hat.
Damit konvergieren auch Kraft und Kopfblock des vorbereiteten
vollstaendigen Fensters gegen den angegebenen Grenzwert.

## Warum die native Ablage den schnellen Achsenwechsel nicht liefert

Sei $\mu_n$ die geometrisch gewichtete Summe von Positions- und
Richtungsmarken. Bei einem neuen Write gilt exakt

$$
\mu_{n+1}-\mu_n=-\alpha\mu_n+\alpha\delta_{z_{n+1}}
                -\alpha q^H\delta_{z_{n-H+1}} .
$$

Ihre Totalvariationsnorm (Gesamtmasse des Betragsmasses)
ist hoechstens $2\alpha$, weil $\|\mu_n\|=1-q^H$.
Fuer einen festen Probeort sind die Ableitungskerne des
skalaren und orientierten Gaussreadouts gleichmaessig
beschraenkt; die Richtungsmarke hat Norm hoechstens eins.
Sei $C$ die Summe dieser Bounds mit den festen Gains.
Dann aendert sich der eingefrorene Kopfblock nach $k$ Writes
um hoechstens $2Ck\alpha$ in Operatornorm. $J_x$ und $J_z$
sind um $\sqrt2$ getrennt, weil sie antikommutieren und
beide Quadrat $-I$ haben. Zwischen ihren kleinen
Umgebungen braucht der Ein-Schreiber-FIFO daher bei gleicher
Probe mindestens eine Zeit von Ordnung $1/\alpha$ in Updates.
Diese Schranke betrifft die Aenderung durch frische Ablagen am
**selben** Probeort, nicht wechselnde Probeorte oder
getrennt adressierbare, bereits praesente Speicheranteile.

**Konsequenz.** Orientierung liefert gegenueber der skalaren
Ablagedichte eine neue beobachtbare Antwort. Nicht gezeigt sind
autonome Bildung und Stabilitaet der gerichteten Historien,
die unabhaengigen Ports des
[Phasentests](fifo_4d_controlled_axes_2026-12-11.md)
und eine kohaerente Quantenmessung. Der lange Ein-Schreiber-Pfad
liefert nicht die im Vergleich benutzte schnelle Auswahl
fertiger Achsen. Der naechste sinnvolle Test ist daher die
selektive Ansprache bereits gleichzeitig vorhandener lokaler
Anteile, nicht ein neuer Kreislauf. Die
[Festtests](../../tests/test_fifo_oriented_axis_selection.py)
benutzen die vorhandenen Kraftfunktionen und den endlichen
Kopf-Jacobian, keine Bahnintegration.

Der [Zwei-Adressen-Vergleich](fifo_oriented_local_addresses_2026-12-11.md)
zeigt die selektive Auslese innerhalb derselben vorbereiteten
Spur. Fortgesetzte lokale Erneuerung und eine von der Auslese
unterscheidbare gegenseitige Wirkung bleiben offen.
