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
