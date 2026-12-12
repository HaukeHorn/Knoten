# Der Abstand zweier Maxima kann im Ein-Schreiber-Modell verzweigen

Stand: 2026-12-03. Analytischer Anschluss an die
[stationaeren zwei Maxima](fifo_two_peak_response_2026-12-01.md).
Fuehrt dieselbe gemittelte Regel auf demselben Ring weiter.
Zwei geschlossene Vergleichswahlen, keine Zielbahn und kein
Parameterscan.

## Entscheidendes Ergebnis

Es gibt einen stabilen Zwei-Maxima-Ast mit **nicht
gegenueberliegenden** Peaks, aus nur einem Schreiber
und dem bestehenden periodisierten Doppelgauss.
In dieser Vergleichswahl entspringt der neue Ast
einer relativen Positionsmode, nicht einer
ungleichen Hoehe. Mit der Rauschstaerke des ersten
Ringvergleichs ist die Reihenfolge **umgekehrt**:
Die Hoehenmode wird instabil, solange relative
Positionsstoerungen noch abklingen.

Damit ist der relative Abstand ein erzeugter Formparameter
der gemittelten Spur und nicht in der Ringgeometrie auf
$\pi$ festgeschrieben. Er ist bei festen Parametern aber
auch nicht frei: Das neue Muster besitzt weiterhin nur
eine neutrale gemeinsame Orientierung. Die beiden Peaks
sind Auspraegungen einer schwachen Modulation auf einem
geteilten Hintergrund, keine autonomen Teilchen.

## Zwei Moden an derselben Schwelle

Wie zuvor bezieht sich die Dichte auf das normierte
Haarmass. Verwende $K=B G_2-G_1$ mit
$\widehat G_s(j)=e^{-s^2j^2/2}$.
Setze $p_j=e^{-\varepsilon^2j^2/2}$,
$r=p_1^{-1}-1$, $R=p_2^{-1}-1=(1+r)^4-1$
und $c_j=j^2p_j/(1-p_j)$. Die linearen Exponenten
bei Gleichverteilung seien $\mu=T_1-1$, $\delta=T_2-1$,
mit $T_j=-\eta c_j\widehat K_j$. Sie lassen sich
unabhaengig durch $\eta$ und $\eta B$ variieren,
weil die beiden Fourierzeilen nicht proportional sind.
Die geschlossene Doppelwahl $T_1=T_2=1$ ergibt

$$
B_* =\frac{c_1e^{-1/2}-c_2e^{-2}}{c_1e^{-2}-c_2e^{-8}},
\qquad \eta_*=-\frac1{c_2\widehat K_2}.
$$

Fuer beide folgenden Rauschwerte liegt $B_*$ zwischen
null und $e^{3/2}$. Alle $j\ge3$ bleiben strikt stabil:
$c_j$ faellt mit $j^2$, und
$|\widehat K_j|/|\widehat K_2|
\le e^{-(j^2-4)/2}/(1-e^{-9/2})$.
Die kritischen Fourierkoeffizienten seien $z=u_1$ und $w=u_2$,
mit $u_j=\int e^{-ijx}\rho(x)m(dx)$.

Nach Eliminieren der nichtkritischen stationaeren
Gleichungen lauten die fuehrenden gemischten Terme
der langsamen ODE-Residuen

$$
G_1=\mu z+C\bar z w+\cdots,\qquad
G_2=\delta w+D z^2+\cdots,qquad
C=\frac{R(1-r)}{2r}-1,\qquad D=\frac{2r(1+r)}{R}>0.
$$

Zur Kontrolle: Fuer $F=P_\rho^*\rho-\rho$
berechnet man die Fourierkoeffizienten mit dem verschobenen
Kopf $x-\eta(K*\rho)'(x)$ und dem Faktor $p_j$.
Die quadratischen Koeffizienten von $\bar z w$ und $z^2$
vor der Umrechnung sind

$$
 p_1[-\eta(2\widehat K_2-\widehat K_1)
           -2\eta^2\widehat K_2\widehat K_1],\qquad
 p_2[-2\eta\widehat K_1+2\eta^2\widehat K_1^2].
$$

Am Doppelpunkt gilt $\eta\widehat K_1=-r$ und
$\eta\widehat K_2=-R/4$. Weil
$F=(I-P_\rho^*)(\pi_\rho-\rho)$, muss man auf
den kritischen Moden durch $1-p_j$ teilen.
Die variable Operatorabweichung traegt bei diesen
quadratischen Koeffizienten nichts bei, weil die
lineare ODE auf dem kritischen Modenraum dort null ist.
Der stationaere Einbau der uebrigen Moden aendert
die quadratischen Terme ebenfalls nicht.

## Welche Stoerung wird zuerst instabil?

Im $\pi$-periodischen Unterraum besteht fuer $\delta>0$
klein der bisherige symmetrische Ast $z=0,w=a>0$,
mit $a\asymp\sqrt\delta$. Das gilt fuer beide
Vergleichswahlen: In der [Fourierrechnung fuer den Einzelast](fifo_two_peak_response_2026-12-01.md#nichtlineare-saettigung-und-stabilitaet)
ist jetzt der Phasenkoeffizient $c=-2R$ und
$d_4=16\eta_*\widehat K_4<0$. Der zweite harmonische
Koeffizient ist positiv, weil $-c+c^2/2>0$ und
der Modus 4 stabil ist. Im kubischen Rest des Modus 2
sind $c/2-d_4/2-cd_4/4=-R+(R-1)d_4/2$ sowie
$-c^2/8+c^3/16$ negativ fuer $R\ge1$.
Die radiale Rate ist daher $-2\delta+O(\delta^2)$
bei festem $\mu$ in der Naehe der betrachteten Schwelle.

Stoerungen der Hoehen (Reflexionsmodus $\cos x$)
und der relativen Positionen ($\sin x$) trennen sich
linear. Die genauen kleinen Eigenwerte sind

$$
\lambda_{\rm Hoehe}=\mu+Ca+O(a^2),\qquad
\lambda_{\rm Abstand}=\mu-Ca+O(a^2)
$$

fuer $|\mu|=O(a)$. Die Schur-Korrektur durch hoehere
Moden ist $O(a^2)$, da die Mischbloecke am uniformen
Zustand null sind und ihr stabiles Spektrum Abstand haelt.
Bei $r=2^{1/4}-1$ ($p_2=1/2$) ist $R=1$ und $C>0$:
Die Hoehenmode kreuzt zuerst. Die Abstandsmode
ist dort immer noch etwa $-2Ca<0$.
Bei $r=1$ ($p_1=1/2$, $p_2=1/16$, $R=15$)
ist $C=-1$ und die Abstandsmode kreuzt zuerst.
Bei beiden Wahlen ist die Kreuzung transversal:
$\partial_\mu a=O(a)$ und der Eigenwert hat
$\mu$-Ableitung $1+O(a)$.

## Der verschobene Ast ist lokal stabil

Fuer $r=1$ arbeite in der Spiegelklasse $x\mapsto\pi-x$,
also $z=i b$ und $w$ reell. Diese Klasse enthaelt
die Abstandsmode, nicht die Rotationsmode oder die
Hoehenmode. Sei $w=a$ die symmetrische Loesung am
zweiten Uebergang. In der stationaeren Modus-2-Gleichung
treibt $-D b^2$ die Korrektur von $w$.
Die radiale Ableitung ist $-2\delta+O(\delta^2)$.
Der implizite Funktionssatz gibt daher am Uebergang

$$
\left.\frac{d w}{d(b^2)}\right|_{b=0}
=-\frac{D}{2\delta}(1+O(a)).
$$

Die Modus-1-Gleichung hat, durch $b$ geteilt,
Ableitung $-C+O(a)$ nach $w$. Der resultierende
kubische Koeffizient ist
$CD(1+O(a))/(2\delta)+O(1)<0$.
Damit ist die sekundaere Verzweigung superkritisch
und in der Spiegelklasse stabil. Im anderen
Spiegelraum bleibt die Hoehenmode negativ; die
gemeinsame Rotation bleibt exakt neutral. Uebriges
Spektrum bleibt bei festem kleinen $\delta$ negativ.
Somit ist auch die volle Rotationsfamilie lokal
transversal attraktiv. Das Vorzeichen des stationaeren
Koeffizienten entscheidet hier auch die lokale
dynamische Verzweigung: Bei festem $\delta>0$ kreuzt
ein einfacher Eigenwert mit positiver Steigung.
Bei der ersten Wahl $C>0$
fuehrt der analoge reelle Hoehenast zu einem
positiven kubischen Koeffizienten und ist lokal
subkritisch, kein stabiler Ersatz nahe diesem Uebergang.

Bei festem kleinem $a$ und $b\to0$ haelt die
$C^2$-Naehe die beiden Maxima. Der Sinusanteil
$-2b\sin x$ verschiebt die Peaks nahe $0$ und $\pi$
in entgegengesetzte Richtungen, mit Ableitungen
nach $b$ von $-1/(4a)+O(1)$ und $1/(4a)+O(1)$.
Die Spiegelung $x\mapsto\pi-x$ erzwingt gleiche
Hoehen, aber nicht mehr Abstand $\pi$.
Die beiden Vorzeichen von $b$ sind durch eine
gemeinsame Drehung um $\pi$ verwandt. Sie bilden
nicht zwei unabhaengig einstellbare Koordinaten.

[Dangelmayrs 1:2-Resonanz](https://doi.org/10.1080/02681118608806011)
ist die bekannte Symmetriestruktur fuer diese Art
gemischter stationaerer Moden. Neu fuer den Vergleich
ist ihre konkrete Koeffizienten- und Vorzeichenrechnung
aus dem eingefrorenen **diskreten** Schreiber.
Die [festen Kontrollen](../../tests/test_fifo_relative_peak_bifurcation.py)
pruefen beide kritischen Spektren und die gemischten
Koeffizienten ohne Trajektorien.

**Grenze fuer die Paarfrage.** Ein relatives Signal wurde
nicht nur gemessen, sondern tritt als nichtlineare
stationaere Form auf. Der Abstand wird jedoch gemeinsame
Musterdynamik, nicht eine freie mechanische Paarkoordinate.
Ein quantitativer Transfer zu endlichem FIFO nahe **beiden**
Schwellen oder zu lokalisierten Traegern im offenen
Raum ist nicht gezeigt. Der vorherige feste
[Messfenster-Grenzwert](fifo_two_peak_detection_2026-12-02.md)
ist nicht gleichmaessig bis zu dieser doppelten Schwelle.
