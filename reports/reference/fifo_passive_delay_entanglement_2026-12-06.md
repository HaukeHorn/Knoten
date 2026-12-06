# Was eine spaetere Memory-Kreuzantwort im passiven Medium kostet

Stand: 2026-12-06. **Gesetzter thermischer Quantenvergleich**,
Fortsetzung des [reinen Kreuzkanals](fifo_gaussian_entanglement_threshold_2026-12-06.md)
und der [thermischen Abtastung](fifo_thermal_sampling_2026-11-22.md).
Kein aus FIFO hergeleitetes Medium und keine Zieltrajektorie.

**Ergebnis.** Ein passiver, frequenzaufgeloester Zwei-Port-Kanal
kann eine geometrische Eigenantwort und eine spaeter beginnende
geometrische Kreuzantwort gemeinsam tragen. Dafuer ist eine
mit der diskreten Verzoegerung wachsende Eigenantwort noetig.
Aus derselben Antwort folgt das Rauschen. Bei langem Halten
bleibt die Phase im Vakuum verschraenkend. Bei endlicher
Temperatur muss bei laengerer Verzoegerung auch die
Temperatur gesenkt werden, um denselben Test zu bestehen.

## Ein Kanal, zwei feste Antwortfolgen

Seien $0\le q<1$ der Retentionsfaktor, $m\ge1$ die
erste Kreuzstufe und $\Delta$ der Zeitabstand der Proben.
Der Antwortblock beim Lag $j\ge1$ sei

$$
R_j=g(1-q)q^{j-1}I+
  h\mathbf1_{j\ge m}(1-q)q^{j-m}X,qquad
X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad g>0,\ h\ne0.
$$

Die Eigenantwort an beiden Ports beginnt bei Lag eins.
Die gegenseitige Antwort beginnt bei Lag $m$. Lokale
Phasen oder ein instantaner Kreuzterm werden nicht
nachgestellt. Auf $0<\vartheta<\pi$ ist der
dissipative Spektralteil
$S(\vartheta)=g s_1(\vartheta)I+h s_m(\vartheta)X$, mit

$$
s_m(\vartheta)=(1-q)
  \frac{\sin(m\vartheta)-q\sin((m-1)\vartheta)}
       {1-2q\cos\vartheta+q^2}.
$$

Im aufgeloesten Band verlangt thermisches
Detailgleichgewicht $S\succeq0$. Da $s_1>0$, ist dies
aequivalent zu $g\ge |h|\sup|s_m/s_1|$. Die
Ungleichung $|\sin(j\vartheta)|\le j\sin\vartheta$ gibt
als obere Schranke $m+q(m-1)$. Am Rand $\vartheta\to\pi^-$
sind die beiden Sinusvorzeichen entgegengesetzt;
dort wird die Schranke erreicht. Also gilt die exakte
Bedingung

$$
g\ge g_{\min}=|h|[m+q(m-1)] .
$$

Beide Normalports lassen sich dann durch passive
Oszillator-Spektraldichten im aufgeloesten Band
realisieren. Fuer $b=\beta\hbar/\Delta>0$ ist das
nicht symmetrisierte Spektrum bei positiver Frequenz
$2S/(1-e^{-b\vartheta})$; die negative Seite folgt per
Detailgleichgewicht. Damit ist das symmetrische
Phasenrauschen auf der positiven Seite

$$
\nu(\vartheta)=S(\vartheta)\coth(b\vartheta/2),
$$

gerade fortgesetzt. Im Vakuum entfaellt der Coth-Faktor.
Das ist dieselbe Kopplung, keine unabhaengige Wahl der
Rauschstaerke; siehe [Callen und Welton](https://doi.org/10.1103/PhysRev.83.34).
Der Preis fuer zusaetzliche Kreuzstufen ist hier
eine groessere Eigenantwort, auch wenn h konstant bleibt.

## Ob bei gleicher Kraft ein Bahnqubit-Kontrast uebrigbleibt

Beide Quellen werden wie im vorherigen Test mit derselben
konstanten Einzelamplitude $f_0$ fuer $N$ Proben gehalten.
Fuer $N>m$ ist die gemischte Phase

$$
\Theta_N=h f_0^2 A_N,\qquad
A_N=L-\frac{1-q^L}{1-q},\qquad L=N-m+1 .
$$

Die Anlaufstufen liefern noch keine gemeinsame Phase.
Die Zweigphasenkovarianz ist $f_0^2 V_N$, mit

$$
V_N=\int_{-\pi}^{\pi}\frac{d\vartheta}{2\pi}
  \left|\sum_{n=0}^{N-1}e^{in\vartheta}\right|^2\nu(\vartheta).
$$

Zur Positivkontrolle waehle die Amplitude durch
$|\Theta_N|=\pi$, nicht durch einen Kontrastfit.
Da $A_N/N\to1$, tastet der auf N normierte Fejer-Kern
die Rauschdichte bei null ab. Im Vakuum ist
$\nu(0)=0$: Die Dephasierung verschwindet im langen
schwachen Plateau bei festgehaltener Phase. Die
Grenzausgabe ist die ideale verschraenkende Zweigphase.

Bei festem endlichem b ist der Einzelarm-Exponent
$\Gamma$ im langen Plateau und der Betrag des
Korrelationskoeffizienten $\rho$ dagegen

$$
\Gamma=\frac{\pi g}{|h|b(1-q)},\qquad
\rho=\frac{|h|[m-q(m-1)]}{g}.
$$

Die lokalen Sichtbarkeiten sind $e^{-\Gamma}$ und
die gemischten $e^{-2\Gamma(1\pm\rho)}$. Einsetzen in
das [Zweiqubit-Kriterium](retarded_scalar_two_probe_entanglement_2026-12-06.md)
gibt exakt

$$
\sinh[\Gamma(1+\rho)]\sinh[\Gamma(1-\rho)]<1
$$

fuer Verschraenkung des Grenzzustands. Eine strikte
Entscheidung uebertraegt sich auf hinreichend lange
endliche Plateaus; der Gleichheitsfall bleibt offen.
Ein groesseres g als $g_{\min}$ fuegt nur positive lokale
Phasenkovarianz hinzu. Es kann einen separablen
Vergleich bei $g_{\min}$ nicht retten.

Fuer festes $0<q<1$ und wachsendes m naehert sich
$\rho$ selbst beim minimalen g dem Wert
$(1-q)/(1+q)<1$. Die zugehoerige obere Schwelle fuer
$\Gamma$ bleibt endlich. Zugleich waechst
$g_{\min}/|h|$ linear in m. Daher muss die
dimensionslose inverse Temperatur b im besten Fall
mit m wachsen, wenn die Verschraenkung am langen
Plateau erhalten bleiben soll. Das ist eine Aussage
ueber diesen Kanal und keine universelle
Temperaturgrenze fuer Gravitation.

## Abtastverzoegerung ist keine Signallaufzeit

Die Positivkontrolle behandelt das Band unterhalb
der Nyquist-Grenze als physikalisch voll aufgeloest.
Die Kreuzantwort hat deshalb zwar exakt null an den
ersten $m-1$ positiven Proben. Der kontinuierliche
Kommutator ist aber die Fouriertransformierte eines
kompakt getragenen Spektrums und analytisch in der Zeit.
Auf einem offenen Intervall kann er nicht verschwinden,
ohne identisch null zu sein. Eine strikte raeumliche
Signallaufzeit wie im [lokalen Skalarfeld](retarded_scalar_two_probe_entanglement_2026-12-06.md)
folgt also nicht aus diesem Abtasttest.

Das trennt zwei Anforderungen: Die Eigenantwort und
das Rauschen koennen konsistent aus **einem**
passiven Referenzmedium folgen, und dennoch fehlt
ein raeumlicher Ausbreitungsmechanismus mit echtem
Kausalrand. Beides muesste aus einer gemeinsamen
Mikrodynamik folgen. Die [festen Spektral- und Matrixkontrollen](../../tests/test_fifo_passive_delay_entanglement.py)
pruefen die Antwortgrenze und zwei Temperaturfaelle,
nicht die Entstehung dieses Mediums aus Knoten.
