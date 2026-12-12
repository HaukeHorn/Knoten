# Zwei weit getrennte mobile Traeger passen nicht in ein FIFO-Fenster

Stand: 2026-12-12. Analytischer Test der unveraenderten
Ein-Schreiber-Regel im offenen Raum. Keine Zieltrajektorie.

Der [bisherige Reichweitentest](fifo_single_writer_pair_range_2026-12-03.md)
setzt zwei feste Gebiete voraus. Die folgende Schranke braucht weder feste
Gebiete noch vorab identifizierte Zentren: Auch **nachtraeglich** um eine
wandernde oder rotierende Spur gelegte Kugeln koennen nicht gleichzeitig
viel frische Memory-Masse und beliebig grossen Abstand haben. Fuer einen
weit getrennten Paargrenzfall genuegt daher kein Wechsel des Bezugssystems.

## Ein notwendiger Test an einem Zeitpunkt

Die Rohspur am Schritt $n$ ist $\mu_n=\sum_{j=0}^{H-1}\alpha q^j\delta_{X_{n-j}}$,
mit $q=1-\alpha$, $0<\alpha<1$; fehlende Marken zaehlen null.
Erlaubt ist $H=\infty$ mit $q^H=0$. Fordere in jeder Kugel vom festen
Radius $R$ mindestens Masse $0<\beta<1$. Waehle $L\ge1$ minimal so,
dass $q^L-q^H<\beta$, mit $L\le H$ bei endlichem Horizont. Eine solche Kugel
muss einen der letzten $L$ Writes enthalten: Alle aelteren Marken
zusammen haben schon weniger Masse als $\beta$. Das bleibt wahr, wenn
vorbereitete alte Marken noch vorhanden sind.

Fuer zwei Kugeln mit Zentrumsabstand mindestens $D>2R$ muessen also zwei
Orte aus demselben letzten $L$-Fenster mindestens $D-2R$ auseinanderliegen.
Das Argument gilt pfadweise, sogar wenn die Zentren von der ganzen Bahn
abhaengen. Es braucht keine Zuordnung der Marken zu historischen
Traegermittelpunkten. Ist $L=1$, ist das Paar unmoeglich.

Setze $m=L-1\ge1$ und betrachte $n\ge m$. Der native Schritt hat Drift
$b_n$ mit $|b_n|\le v$ und unabhaengige Innovationen
$\varepsilon\xi_{n+1}$, $\xi_i\sim N(0,I_d)$. Bei den vorhandenen
beschraenkten Kraft- und Richtungsreads folgt $v$ aus ihren Gains und
dem Gesamtgewicht, nicht aus einer Bahnanpassung. Im Fenster ist der
Bahndurchmesser hoechstens $mv+2\max_{0\le k\le m}|Z_k|$, wobei $Z_k$
die partielle Rauschsumme ab Fensterbeginn ist. Folglich gilt fuer
$\Delta=D-2R-mv>0$ bei $\varepsilon>0$:

$$
\mathbb P(\exists\,c_A,c_B:\ |c_A-c_B|\ge D,
  \ \mu_n(B_R(c_A)),\mu_n(B_R(c_B))\ge\beta)
\le \min\left\{1,\ 2d\,e^{-\Delta^2/(8d\varepsilon^2 m)}\right\}.
$$

Eine Koordinate der Rauschsumme muss den Betrag $\Delta/(2\sqrt d)$
erreichen. Die Exponentialmartingal-Schranke fuer beide Vorzeichen
liefert die rechte Seite. Bei $\varepsilon=0$ ist das Ereignis fuer
$\Delta>0$ ausgeschlossen. Die Schranke gilt bedingt auf jede Historie
beim Fensterbeginn. Daher gilt fuer durchgehenden Paarerhalt ueber $k$
solche disjunkten Rauschfenster die $k$-te Potenz der Einzelgrenze;
dafuer genuegt bereits die Forderung an deren Endpunkten.

Bei der langsamen Skalierung $v=\alpha V$, $\varepsilon=\sigma\sqrt\alpha$
gilt $\alpha m\le\log(1/\beta)$: Aus der Minimalitaet von $L$ folgt
$q^m\ge\beta$. Die Schranke bleibt damit gleichmaessig in Horizont und
Schrittweite wirksam. Bei festen $R,\beta,V,\sigma$ verschwindet die
Paarwahrscheinlichkeit fuer $D\to\infty$. Die Analogie zum
[Wiederbesuchsproblem eines Schreibers](https://arxiv.org/abs/1202.5619)
erklaert den Engpass; der Beweis hier setzt keine feste Besuchsliste voraus.

## Was damit fuer die Paarfrage entschieden ist

Die Grenze gilt auch fuer feste lokale Kraft- oder Drehreadouts aus
gewichteten, kurzreichweitigen Kernelbeitraegen. Sei deren einzelner
Beitrag vor der Altersgewichtung, einschliesslich beschraenkter
Richtungsmarke, durch $C>0$ begrenzt
und fuer Abstand $\ge R$ durch $t_R\to0$. Nach Abzug eines festen
Leerwerts ist der Readout-Betrag hoechstens
$C\mu_n(B_R(c))+t_R$. Ein reproduzierbares Signal der Groesse
$\delta>0$ verlangt daher bei festem $R$ mit $t_R\le\delta/2$
mindestens $\beta=\delta/(2C)$ lokale Masse. Zwei solche Signale koennen
dem Reichweitentest nicht durch eine andere Wahl der Zentren entgehen.

Wenn zwei isolierte Traeger im Vergleich jeweils mit positiver
Wahrscheinlichkeit sichtbar bleiben, hat das Produkt aus den isolierten
Versuchen eine positive gemeinsame Wahrscheinlichkeit, unabhaengig vom
Abstand. Dass die native gemeinsame Spur diesen Grenzfall nicht erreicht,
scheitert bereits an der Koexistenz, also vor dem Kopplungstest.
Ein nahes gebundenes Muster, ein nichtlokaler Traeger oder ein Readout,
der verschwindende Masse mit wachsendem Gain verstaerkt, ist nicht
ausgeschlossen. Solche Vorschlaege muessen aber gesondert begruenden,
wie daraus unabhaengige Traeger im Trennungsgrenzfall werden.
