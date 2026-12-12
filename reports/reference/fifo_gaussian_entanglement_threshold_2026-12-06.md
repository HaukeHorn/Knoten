# Wann eine verzoegerte Memory-Antwort zwei Bahnqubits verschraenken kann

Stand: 2026-12-06. **Gesetzter Gaussscher Quanteneinfluss**,
kein aus dem nativen FIFO hergeleitetes Rauschen und keine
Zielsimulation. Verbindet die
[Positivitaetsgrenze des Einflussfunktionals](fifo_gaussian_influence_2026-11-22.md)
mit dem [Zwei-Bahnqubit-Test](retarded_scalar_two_probe_entanglement_2026-12-06.md).

**Ergebnis.** Bei rein verzoegertem gegenseitigem Readout und
zeitlich weisser, austauschsymmetrischer Dephasierung kann
die **minimal zulaessige** Rauschstaerke bereits entscheiden:
Ein einzelner Lag kann im betrachteten Protokoll nicht
verschraenken. Bei mehr als einem geometrischen Lag gibt es
eine positive quantisierte Referenz, die verschraenkt. Fuer
die Referenzphase $\pi$ gilt eine staerkere Bedingung.

## Ein konkreter Zwei-Port-Vertrag

Sei $X=\begin{pmatrix}0&1\\1&0\end{pmatrix}$ die Austauschmatrix
der beiden Ports. In der linearen Antwort $R$ steht im
Zeitblock $(n,n-j)$ nur der Kreuzterm $c_j X$, $j\ge1$.
Die $c_j\ge0$ sind summierbar und $C=\sum_j c_j>0$.
Es ist keine instantane gemischte Phase eingesetzt.
Zeitlich weisses Rauschen heisst $N=I_{\rm Zeit}\otimes N_0$,
mit reeller, unter Austausch symmetrischer Matrix
$N_0=n_0 I+n_c X$. Dies ist **Phasenrauschen**, nicht
die Varianz der Ortsinnovationen im nativen FIFO.

Die hermitesche Einflussmatrix $N+i(R-R^T)/2$ muss in
jedem Zeitfenster positiv sein. Das stationaere
Fouriersymbol lautet, bis auf die Wahl des Frequenzvorzeichens,
$N_0+s(\vartheta) X$ mit

$$
s(\vartheta)=\sum_j c_j\sin(j\vartheta),\qquad
s_*=\sup_\vartheta |s(\vartheta)| .
$$

Austauschsymmetrie und die entgegengesetzten Vorzeichen
von s geben **genau** $n_0\ge s_*+|n_c|$.
Somit ist $s_*I$ die kleinste zulaessige Kovarianz:
Jede andere erlaubte Matrix unterscheidet sich um eine
positive Kovarianz. Diese Differenz entspricht einer
zusaetzlichen Mischung lokaler Phasen und kann keine
Verschraenkung erzeugen. Das minimale Rauschen ist
durch die schon konstruierte Vakuum-Impulsfolge als
Quantenreferenz realisierbar, nicht aus der Memory-Regel
abgeleitet. Zur allgemeinen Methode siehe
[Feynman und Vernon](https://doi.org/10.1016/0003-4916(63)90068-X).

## Was Phase und Rauschen gemeinsam erlauben

Fuer Zweiglabels $a,b\in\{0,1\}$ lege die
Quellenhistorie $x_n=f_n(a,b)$ fest. Dasselbe reelle Profil
$f_n$ gilt an beiden Ports. Der antisymmetrische Zeitteil
hat zwischen solchen Profilen keinen Beitrag.
Die gemischte Phase und die beiden gleichen
Sichtbarkeitsexponenten bei minimalem Rauschen sind

$$
\Theta=\sum_{j\ge1} c_j\sum_n f_n f_{n-j},\qquad
\gamma=\tfrac12 s_*\sum_n f_n^2 .
$$

Das Profil ist ausserhalb des Protokolls null. Ein
Produkt aus zwei $|+\rangle$-Zustaenden erfahrt damit
eine bedingte Phase und zwei lokale Dephasierungen
mit Sichtbarkeit $v=e^{-\gamma}$. Nach lokaler
Phasenkorrektur haben die vier Zweige Phasen
$(\Theta/4,-\Theta/4,-\Theta/4,\Theta/4)$.
Die partielle Transposition zerfaellt in zwei Bloecke.
Ihre Eigenwerte, mit vier multipliziert, sind

$$
1+v^2\pm2v|\cos(\Theta/2)|,qquad
1-v^2\pm2v|\sin(\Theta/2)| .
$$

Der erste Block ist nichtnegativ. Nach dem
[Peres-Horodecki-Kriterium](https://arxiv.org/abs/quant-ph/9605038)
fuer zwei Qubits ist die Ausgabe genau dann verschraenkt,
wenn $\sinh\gamma<|\sin(\Theta/2)|$.
Weil der Kanal in der Zweigbasis diagonal wirkt,
kommutieren lokale diagonale Filter mit ihm. Jedes reine
Produkt laesst sich durch solche Filter aus $|++\rangle$
erhalten. Ist diese Ausgabe separabel, gilt das daher
fuer jede separable Eingabe in diesem Protokoll.

Fuer jedes Profil ist $|\Theta|\le C \sum_n f_n^2$
per Cauchy-Schwarz, also $\gamma\ge (s_*/C)|\Theta|/2$.
Das liefert zwei scharfe Faelle:

- **Ein Lag:** $s_*=C$. Wegen
  $\sinh\gamma\ge\gamma\ge|\Theta|/2\ge|\sin(\Theta/2)|$
  gibt es keine Verschraenkung, auch bei optimalem
  Rauschen und beliebigem gemeinsamem Profil.
- **$s_*<C$:** Auf einem langen konstanten Plateau
  erreicht $|\Theta|/\sum_n f_n^2$ fast C. Die Bedingung
  $\gamma<|\Theta|/2$ ist dann strikt. Bei hinreichend
  kleinem, nichtnulligem Phasenbetrag bleibt wegen der
  linearen Anfangsterme auch
  $\sinh\gamma<|\sin(\Theta/2)|$ erfuellt.
  Zwei positive aufeinanderfolgende Lags genuegen fuer
  $s_*<C$: Ihre Sinusfaktoren koennen nicht gleichzeitig
  eins oder gleichzeitig minus eins sein.

Fuer die geometrische ungekappte Antwort
$c_j=C(1-q)q^{j-1}$, $0\le q<1$, ist
$s_*/C=1/(1+q)$. Auf einem Plateau der Laenge $L$
ist bei Einzelamplitude $f_0$

$$
\Theta=C f_0^2\left[L-\frac{1-q^L}{1-q}\right].
$$

Der Anlauf kostet also Phase, nicht aber das weisse
Phasenrauschen pro Zeiteinheit. Bei $|\Theta|=\pi$ ist
Verschraenkung genau dann fuer **ein hinreichend langes**
Plateau moeglich, wenn
$q>\pi/[2\operatorname{arsinh}(1)]-1\approx0.782$.
Das ist eine strengere Bedingung als Verschraenkung
bei kleiner Phase.

## Was die Positivkontrolle nicht leistet

Der Kreuzterm ohne lokale Antwort ist kein aufgeloestes
passives Gleichgewichtsmedium: In der symmetrischen
und antisymmetrischen Portkombination hat er
entgegengesetzte dissipative Vorzeichen. Bei aufgeloestem
thermischem Detailgleichgewicht muss die Differenz der
positiven und negativen Frequenzspektren auf der
positiven Halbseite nichtnegativ sein, wie im
[thermischen Abtasttest](fifo_thermal_sampling_2026-11-22.md).
Einer der beiden reinen Kreuzkanaele verletzt dies
ueberall dort, wo s nicht null ist. Ein physikalischer
Mediumkandidat muss daher die eigenen Antworten,
das Rauschen und die raeumliche Ausbreitung mitliefern.

Die Verschraenkung entsteht hier durch die gemeinsame,
**eingesetzte Quantenumgebung**, nicht weil eine
klassische Speicherfolge ploetzlich eine gemeinsame
Quantenoperation implementiert. Ein klassischer
Messkanal wie bei [Kafri et al.](https://doi.org/10.1088/1367-2630/16/6/065020)
ist ein anderer Informationsvertrag. Getrennt bleiben
auch die Frage einer abgeleiteten mechanischen Kopplung
und der eigentliche Gravitationsgrenzfall. Die
[festen Matrixkontrollen](../../tests/test_fifo_gaussian_entanglement_threshold.py)
pruefen beide Seiten der Schwelle, keine native Paarbahn.
