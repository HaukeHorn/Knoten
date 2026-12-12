# Eine kollektive Fernantwort des gemittelten Ein-Schreiber-FIFO

Stand: 2026-12-03. Ableitung im nacheinander genommenen Mittelungs-
und Grossboxgrenzwert, keine neue native Update-Regel und kein Ziellauf.

**Ergebnis.** Eine vorbereitete lokale Dichteerhoehung erzeugt im
gemittelten Ein-Schreiber-Modell eine zeitintegrierte $1/r$-Antwort,
obwohl der einzelne Kernel schnell abfaellt. Dazu muss die Kopplung
pro Boxvolumen auf einen kritischen Wert gesetzt werden. Die
Zeitentwicklung ist diffusiv. Die Antwort ist ein Integral ueber
eine abklingende Stoerung, keine dauerhaft wirkende Kraftquelle.

## Ein Schreiber und ein vorbereiteter Impuls

Auf der periodischen 3D-Box mit Seitenlaenge $L$ schreibe $m_L=dx/L^3$.
Bei jeder festen Box gilt der
[Mittelungsgrenzwert](fifo_slow_memory_averaging_2026-12-01.md)
$\dot\mu=\pi_\mu-\mu$ der nativen Regel fuer $t=n\alpha$,
$\alpha\to0$ und $\alpha H\to\infty$. Der Kopf hat pro Schritt
isotropes Gaussrauschen mit Standardabweichung $\varepsilon>0$.
Die zugrunde liegende Kopplung des Kopfes ist $-\eta_L\nabla(K*\mu)$,
mit periodisiertem $K$. $\eta_L$ ist innerhalb jeder Box fest.

Sei $b=\varepsilon^2/2$. Fuer die Gaussmischung aus schmaler
Repulsion und breiter Anziehung gilt in der unperiodischen
Fourierkonvention $\widehat h(k)=\int e^{-ik\cdot x}h(x)\,dx$

$$
-\widehat K(k)=C_a e^{-a_a z}-C_r e^{-a_r z}=\kappa\varphi(z),
\qquad z=|k|^2,\quad a_i=s_i^2/2,\quad C_i=(2\pi)^{3/2}A_i s_i^3,
$$

wobei $a_a>a_r>0$, $C_a>C_r\ge0$ und $\kappa=C_a-C_r$.
Die Gaussbreiten und -amplituden sind beim Boxwechsel fest. Teste
die **explizite Skalierungsannahme** $\eta_L=b L^3/\kappa$.
Fuer $k=2\pi n/L\ne0$ liefert der Mittelungsgrenzwert den linearen
Exponenten $-\gamma(z)$ der relativen Abweichung von $m_L$:

$$
\gamma(z)=1-R(z),\qquad R(z)=\varphi(z)\frac{bz}{e^{bz}-1}.
$$

Der Faktor $L^{-3}$ des normierten Fourierkoeffizienten von $K$
hebt den Volumenfaktor in $\eta_L$ auf. Fuer $z>0$ gilt
$\varphi(z)\le e^{-a_a z}$, also $R(z)<1$. Nahe $z=0$ ist

$$
\gamma(z)=c z+O(z^2),\qquad
c=\frac{C_a a_a-C_r a_r}{\kappa}+\frac b2>0 .
$$

Das ist eine diffusive, reelle Rate, keine Wellenfrequenz.

Sei $f$ glatt und kompakt getragen, mit $Q=\int f(x)\,dx\ne0$.
Praepariere bei $t=0$ die Spur $(1+\delta f_L)m_L$, worin $f_L$ die
Periodisierung von $f$ minus ihren Boxmittelwert bezeichnet und
$\delta$ klein ist. Dies ist ein vorbereiteter Impuls, keine
spontane Formation. Variiere nur diese Anfangsspur. Der lineare
Anteil $P_L(t)$ des nativen Kopfpotentials $\eta_L K*\mu_t$ hat
die von null verschiedenen Fouriermoden

$$
\widehat P_L(k,t)=-b\,\varphi(z)\,\frac{\widehat f(k)}{L^3}
                   e^{-\gamma(z)t}.
$$

## Was im Grossraum erhalten bleibt

Bei festem $L$ klingt der Impuls linear ab. Das Zeitintegral
$S_L=\int_0^\infty P_L(t)\,dt$ ersetzt den Exponentialfaktor durch
$1/\gamma(z)$. Fuer $L\to\infty$ konvergiert die Fourierreihe
lokal gleichmaessig zur Fourierdarstellung auf $\mathbb R^3$
mit Symbol $-b\varphi(|k|^2)\widehat f(k)/\gamma(|k|^2)$.
Abseits von $k=0$ ist es eine Riemannsumme mit schnell abfallendem
Integranden. Nahe null ist $|k|^{-2}$ integrierbar; auch der Betrag
des diskreten Beitrags fuer $0<|k|\le u$ ist hoechstens $C u$,
durch Abzaehlen der Moden in Kugelschalen. Dasselbe Argument
erlaubt die erste Ortsableitung.

Die Differenz $\varphi(z)/\gamma(z)-1/(cz)$ ist glatt bei null und
waechst auch mit Ableitungen im Fourierargument hoechstens polynomial.
Nach Multiplikation mit $\widehat f$ hat ihre inverse Fouriertransformierte
schnellen raeumlichen Abfall. Der verbleibende Term ist exakt
$-b/c$ mal das Newton-Potential von $f$. Fuer $r=|x|\to\infty$ folgt

$$
S(x)=-\frac{b Q}{4\pi c r}+O(r^{-2}),\qquad
-\nabla S(x)=-\frac{b Q}{4\pi c}\frac{x}{r^3}+O(r^{-3}).
$$

Die attraktive Richtung fuer $Q>0$ betrifft das **Integral** der
linearen Drift an einem festen Messort, nicht die Bewegung eines
Kopfes in diesem Feld und nicht die Beschleunigung eines zweiten Knotens.
Die Langwellenterme tragen auf Zeiten der Ordnung $r^2/c$ bei:
Fuer $t=r^2\tau$ und $k=p/r$ konvergiert ihr Zeitfaktor gegen
$e^{-c|p|^2\tau}$. Es gibt keinen Wellen- oder relativistischen
Propagationsnachweis.

## Entscheidung

- **Ohne kritische Skalierung kein solcher Pol.** Unterhalb der
  Schwelle, bei $\eta_L=\theta b L^3/\kappa$ mit festem
  $0\le\theta<1$ ist der Nenner $1-\theta R$ von null getrennt.
  Der integrierte Readout eines glatten lokalen Impulses faellt
  schnell ab. Fester Gain beim Boxwachstum ist sogar $\theta\to0$.
  Bei festem $\theta>1$ werden lange Wellen instabil, statt eine
  stabil integrierbare Fernantwort zu liefern.
- **Keine dauerhafte Quelle.** Der vorbereitete Kontrast hat lokale
  Zusatzmasse von Ordnung $\delta/L^3$ in der nativen
  Wahrscheinlichkeitsnormierung. Der Volumenfaktor der Kopplung
  macht sie erst im Readout sichtbar. Ein Knoten mit endlichem
  Massenanteil liegt ausserhalb dieser Linearisierung.
- **Kein simultaner nativer Grenzwert.** Zuerst wird auf der festen
  Box gemittelt, dann linearisiert und der lineare Impuls zeitlich
  integriert, erst dann waechst die Box. Die kleinste lineare
  Daempfung schliesst sich im Grossraum. Keine gleichmaessige
  Kopfmischung, Fluktuationskontrolle oder nichtlineare Persistenz
  in einer wachsenden Box folgt aus dem Zeitintegral.

[Benaim, Ledoux und Raimond](https://libra.unine.ch/server/api/core/bitstreams/143abea0-7455-4094-965b-5c28b61dfe42/content)
liefern die verwandte ODE-Methode fuer selbstwechselwirkende
kontinuierliche Diffusionen. Der aeltere
[Vielkopf-Dichtevergleich](collective_fifo_screening_2026-11-21.md)
hat einen statischen Pol bei quartischer Relaxation, setzt aber
einen anderen Abschluss voraus. Hier folgen die lineare
Impulsantwort und der diskrete Rauschfaktor aus dem gemittelten
Ein-Schreiber-Prozess. Keines der beiden Resultate leitet eine
dauerhafte Quelle oder eine universelle Kopplung an Materie her.

## Gegenprobe: kein stationaeres Newton-Profil

Nachtrag 2026-12-03. Im selben kritisch skalierten Modell muss ein
stationaerer Mittelungspunkt $\pi_\mu=\mu$ erfuellen: Der eingefrorene
Kopfschritt muss die gelesene Dichte selbst erhalten. Das ist eine
exakte Gleichung, kein angenommener lokaler Diffusionsabschluss.

Setze $J=-K/\kappa$, also $\int J=1$, und $S_b=G_b*$ mit
$G_b(x)=(4\pi b)^{-3/2}e^{-|x|^2/(4b)}$. In der relativen Dichte
$1+u$ lautet der kritische Drift $v=b\nabla(J*u)$. Erlaubt ist eine
signierte Gaussmischung $J$. Ein beschraenkter Grossboxgrenzwert
stationaerer relativer Dichten muss fuer jeden glatten kompakten
Test $f$ die Bilanz

$$
\int_{\mathbb R^3}(1+u(x))[S_b f(x+v(x))-f(x)]\,dx=0
$$

erfuellen. Dazu genuegt lokale schwach-* Konvergenz bei uniform
beschraenkten relativen Dichten: Die gefalteten Driften konvergieren
auf Kompakta, und die uniforme Driftschranke und die Gaussstufe
unterdruecken die Beitraege fern vom kompakten Testtraeger.
Hier entsteht kein stationaeres Wahrscheinlichkeitsmass im offenen
Raum: $1+u$ bezeichnet eine Dichte relativ zum uniformen Hintergrund.

**Ausschluss.** Kein beschraenktes stationaeres $u$ kann bei kritischer
Kopplung den fuehrenden Schwanz
$u(r\vartheta)=r^{-p}F(\vartheta)+o(r^{-p})$ mit $0<p<2$
und stetigem $F\not\equiv0$ tragen. Die Asymptotik gelte gleichmaessig
in der Richtung. Insbesondere braucht das ausgeschlossene
$1/r$-Profil keine Kugelsymmetrie und kein festes Vorzeichen.

Waehle $f_R(x)=\chi(|x|/R)$ mit glattem, monoton fallendem
$\chi$, das bis Radius eins gleich eins und ab Radius zwei null
ist. Sei $\psi_R=S_b f_R$. Die Ableitungen von $\psi_R$ sind
bis auf Gauss-Tails auf eine verbreiterte Schale konzentriert.
Auf dieser Schale ist $u=O(R^{-p})$ und $v=o(R^{-p})$:
$\nabla J$ hat Integral null und die skalierte Dichte aendert
sich bei festem Ortsversatz gleichmaessig um $o(1)$.
Taylorentwicklung nur der Testfunktion liefert, wie in der
[frueheren Schalenrechnung](critical_fifo_stationary_tail_2026-11-21.md),

$$
I_R=\int u(S_b-I-b J*\Delta S_b)f_R
   +b\int u\,\nabla(J*u)\cdot\nabla\psi_R
   +o(R^{1-2p}) .
$$

Die Fehlerordnung folgt aus $\|D^2\psi_R\|_\infty=O(R^{-2})$,
dem Volumen $O(R^3)$ und $|v|^2=o(R^{-2p})$ auf der Schale.
Im linearen Integral heben sich die Terme proportional zu $\Delta$
auf, weil $J$ gerade ist und Integral eins hat. Der Rest ist
$O(R^{-1-p})$, vier Ableitungen des Tests mal Schalenvolumen und
Dichte. Fuer $p<2$ ist das kleiner als die quadratische Ordnung.

Fuer den quadratischen Anteil liefert die Ungeradheit von $\nabla J$
die Symmetrisierung

$$
\int u\,\nabla(J*u)\cdot\nabla\psi_R
=\tfrac12\iint u(x)u(x-h)\nabla J(h)\cdot
[\nabla\psi_R(x)-\nabla\psi_R(x-h)]\,dx\,dh .
$$

Bei $x=Ry$ und festem $h$ konvergiert die mit $R^2$ multiplizierte
Gradientendifferenz gegen $D^2f_1(y)h$. Fuer $|h|\le R/4$ dominieren
die uniformen Schalenschranken und die Gaussmomente; groessere
$h$ sind exponentiell klein. Wegen
$\int h_j\partial_i J(h)\,dh=-\delta_{ij}$ folgt

$$
\lim_{R\to\infty}R^{2p-1}I_R
=-\frac b2\int |y|^{-2p}F(y/|y|)^2\Delta f_1(y)\,dy
=-bp\left(\int_{S^2}F^2\,d\vartheta\right)
     \int_1^2 r^{1-2p}\chi'(r)\,dr>0 .
$$

Die letzte Gleichheit ist radiale partielle Integration. Der
Plateautest misst den Nettofluss durch die Schale. Darum erfasst
er auch $p=1/2$, wo das isotrope Quadrat $1/r$ auf einer blossen
Testschale harmonisch waere. Eine zusaetzliche beschraenkte,
schnell abfallende Drift im Kern koennte den Fluss nicht
kompensieren: Dort ist der Test konstant bis auf Gauss-Tails.
Materieeinspeisung ist nicht Teil dieser Bilanz.

**Auch der Potentialtest.** Angenommen, nur das Potential
$P=-bJ*u$ selbst habe den fuehrenden Schwanz $C/r$, $C\ne0$,
waehrend von der Dichte lediglich $u=O(1/r)$ bekannt sei.
Fuer eine beliebige Folge $|x_j|=r_j\to\infty$ sind die
um $x_j$ verschobenen, mit $r_j$ multiplizierten Dichten nach
Trunkierung bei Abstand $r_j/2$ uniform beschraenkt.
Die geglaetteten Profile $r_j J*u(x_j+\cdot)$ konvergieren lokal
zu $-C/b$. Ihre zweiten Ableitungen sind lokal beschraenkt, also
verschwindet ihr Gradient im Grenzwert. Insbesondere ist
$v=o(1/r)$. Die exakte stationaere Gaussdichte nach dem
verschobenen Pushforward liefert daraufhin
$u-S_bu=o(1/r)$: Im Ball halben Radius ist die Verschiebung
gleichmaessig $o(1/r)$, ausserhalb kostet der Gausskern einen
exponentiellen Faktor. Jede lokale schwach-* Teilgrenze der
skalierten Dichten ist daher unter $S_b$ fest. Eine solche
beschraenkte Funktion ist konstant, denn wiederholte
Waermeglaettung liefert eine Gradientenschranke $O(n^{-1/2})$.
Die Faltung mit $J$ bestimmt die Konstante als $-C/b$.
Da die Zentren beliebig waren, gilt $u=-C/(br)+o(1/r)$,
im Widerspruch zur Flussbilanz. Eine eventuelle Nullstelle
der Gaussmischung im Fourierargument braucht nicht invertiert zu werden.

Die Pruefung ist damit staerker als der isotrope Vergleich mit
rein attraktivem Kernel, aber kein Ausschluss lokalisierter
Kerne ohne Newton-Schwanz oder zeitabhaengiger Quellen. Die
kontinuierliche Aggregations-Diffusions-Theorie von
[Carrillo et al.](https://arxiv.org/abs/1603.07767) betrifft
eine andere Dynamik und liefert diesen diskreten Flusstest nicht.
