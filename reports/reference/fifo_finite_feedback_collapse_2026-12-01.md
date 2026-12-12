# Erhaltene Rueckwirkung: wann die Spur trotzdem kollabiert

Stand: 2026-12-01. Anschluss an die
[erste nachweisbare Pfadskala](fifo_first_detectable_coupling_2026-12-01.md).
Hier bleiben die Ortskoordinaten und die Kernelbreiten fest; Zeitschritt,
Gain und Rauschen gehen gemeinsam gegen null. Keine neue Modellregel,
kein zweiter Schreiber und keine Zieltrajektorie.

## Ein bestehender Grenzfall mit nichtverschwindender Kraft

Fuer die untrunkierte skalare Regel sei $\mu$ eine gefuellte
Spur der Masse eins (eine feste native Masse ist in den Gain absorbierbar).
Schreibe $K=P-Q$, wobei $P$ und $Q$ endliche positive radiale
Gaussmischungen sind (eine der beiden darf null sein).
$P$ liefert im nativen Vorzeichen Abstossung, $Q$ Anziehung.
Mit $q=1-\alpha$, $\eta=g\alpha$, $\varepsilon=\sigma\sqrt\alpha$
und skalierter Modellzeit $t=n\alpha$ erhaelt man

$$
dX_t=-g\nabla(K*\mu_t)(X_t)\,dt+\sigma\,dW_t,qquad
\mu_t=e^{-t}\mu_0+\int_0^t e^{-(t-s)}\delta_{X_s}\,ds .
$$

$g\ge0$, $\sigma\ge0$ und $K$ bleiben fest. Die Kraft
verschwindet jetzt auf der Beobachtungszeit nicht, etwa bei
geeigneter vorbereiteter, gegen den Kopf versetzter Spur.
Die kontinuierliche Architektur ist aus
[Du et al., Gl. (4)](https://arxiv.org/html/2311.11428v3)
bekannt; deren grosse-Distanz-Bedingungen werden hier nicht
uebernommen.

Der Grenzuebergang benutzt dieselbe Brownsche Folge an den
Rasterpunkten in beiden Beschreibungen. In der diskreten Spur
stehen $q^n\mu_0$ und die rechtsseitigen Riemannsummen
$\alpha\sum_{j=1}^n q^{n-j}\delta_{X_j}$. Auf jedem festen
Zeitfenster sind ihre Fehler gegen das Integral durch
Rastergroesse, das Stetigkeitsmodul der Grenzbahn und die
bisherige maximale Kopfabweichung beschraenkt; man kann
beschraenkt-Lipschitz-Readouts verwenden. Die beschraenkte
Lipschitz-Kraft und Gronwall liefern damit gleichmaessige
Konvergenz auf kompakten Zeiten. Dies ist ein gemeinsames
Euler-/Vergessenslimit, nicht die Mittelung bei festem
Rauschen und festem Gain.

## Eine globale Schranke gegen zwei getrennte Spurteile

Fuer einen der positiven Kernel $J$ definiere

$$
D_J(x,\mu)=\tfrac12\langle \delta_x-\mu,,
                         J*(\delta_x-\mu)\rangle\ge0 .
$$

Dies ist der quadratische Abstand zwischen Kopf und Spur in
der Gauss-Kerneinbettung, **keine mechanische Energie**.
Setze $J=P+Q$ und $c_P=\sum_j A_j/s_j^2$ fuer die
Amplituden und Breiten der repulsiven Komponenten
($c_Q$ analog). Die nichtnegative Fourierdarstellung und
Cauchy--Schwarz liefern $|\nabla_xD_P|^2\le2c_P D_P$:
Die quadrierte normierte Richtungsableitung des
Einbettungsprofils betraegt $-\partial_{ee}P(0)=c_P$.
Die Rechnung gilt analog fuer $Q$.

Schreibe $p=\nabla_x D_P$ und $r=\nabla_x D_Q$.
Die Kopfdrift ist $g(p-r)$. In der Kerneinbettung
ist die Spur stetig differenzierbar; ihre Relaxation
$\dot\mu=\delta_x-\mu$ traegt genau $-2D_J$ bei,
waehrend die Kopfdrift
$g(p+r)\cdot(p-r)=g(|p|^2-|r|^2)$ erzeugt. Unterhalb
der ausdruecklichen Schwelle $g c_P<1$ gilt also

$$
\frac{d}{dt}D_J\le -\lambda D_J,qquad
\lambda=2(1-gc_P)>0
$$

ohne Rauschen. Daraus folgen integrierbare Geschwindigkeit,
ein Grenzort $x_\infty$ und $\mu_t\Rightarrow\delta_{x_\infty}$,
aus jeder gefuellten Anfangsspur. Staerkere Anziehung kann
diese hinreichende Schranke nicht aufheben.

Mit positivem $\sigma$ ergaenzt Ito im Erwartungswert
hoechstens $\sigma^2 d(c_P+c_Q)/2$, weil
$|\Delta_xD_J|\le d(c_P+c_Q)$. Daher gilt

$$
E D_J(t)\le e^{-\lambda t}D_J(0)
+\frac{\sigma^2 d(c_P+c_Q)}{2\lambda}
     (1-e^{-\lambda t}).
$$

Wenn zwei Regionen Abstand mindestens $\ell>0$ haben und
jeweils Gewicht mindestens $m>0$ tragen, hat die Spur
mindestens $m$ ausserhalb der offenen Kugel vom Radius
$\ell/2$ um den Kopf. Projiziere den Einbettungsunterschied
auf das Kopfprofil der Norm $\sqrt{J(0)}$. Weil $J$ radial
abnimmt, ergibt sich die notwendige Distanz

$$
D_J\ge D_* = \frac{m^2[J(0)-J(\ell/2)]^2}{2J(0)}
$$

fuer $J\ne0$. Also ist die Wahrscheinlichkeit eines solchen
Paars zu Zeit $t$ hoechstens $\min(1,E D_J(t)/D_*)$,
auch wenn die Regionen nach der Spurbeobachtung gewaehlt
werden. Spaet und bei kleinem $\sigma$ ist das $O(\sigma^2)$
fuer feste Schwellen. Das ist keine Aussage, dass nie
zwei Dichtemaxima auftreten, und kein Nachweis einer
stationaeren absoluten Wahrscheinlichkeitsverteilung.

Die Schranke ist nicht bloss ein Artefakt des Grenzwerts.
Im nativen untrunkierten Schritt gilt exakt
$D_J(x',\mu')=q^2D_J(x',\mu)$. Taylor am alten Kopf und
$\|\nabla_x^2D_J\|\le c_P+c_Q$ liefern

$$
E[D_J(x',\mu')\mid x,\mu]\le
a_\alpha D_J(x,\mu)+q^2\varepsilon^2 d(c_P+c_Q)/2 ,
$$

wobei $a_\alpha=q^2[1+2\eta c_P+
2\eta^2(c_P+c_Q)\max(c_P,c_Q)]$.
Fuer $\eta=g\alpha$ ist $a_\alpha=1-\lambda\alpha+O(\alpha^2)$.
Auch die rauschfreie diskrete Spur kollabiert daher fuer
genuegend kleines $\alpha$ unter derselben strikten
Schranke. Die Identitaet setzt voraus, dass kein
zusaetzlicher alter Punkt am endlichen Rand geloescht wird.

## Positivkontrolle: oberhalb der Schwelle kann der Kopf wandern

Fuer rein repulsiven einzelnen Gausskernel
$P(x)=A e^{-|x|^2/(2s^2)}$, $Q=0$, und $\sigma=0$
liefert die vorbereitete Gerade $X_t=vt e$ mit exponentiell
gewichteter Vergangenheit genau die Bedingung

$$
1=g(A/s^2)\int_0^\infty u e^{-u}e^{-(vu)^2/(2s^2)}\,du .
$$

Die rechte Seite faellt vom Wert $gA/s^2$ strikt auf null.
Damit existiert fuer $gA/s^2>1$ genau eine positive
Geschwindigkeit (bei frei waehlbarer Richtung). Die
globale Kollapsschranke ist in diesem Sinn scharf:
Oberhalb kann nicht mehr jede vorbereitete Bahn zu einem
Punkt gehen. Das ist keine Stabilitaets- oder
Formationsaussage. Und die Spur ist weiterhin das
Gefolge **eines** Kopfs, kein zweiter Traeger.
[Kopp und Klapp](https://doi.org/10.1103/PhysRevE.107.024611)
finden verwandte geradlinige Bewegung mit festem statt
exponentiell verteiltem Zeitverzug.

**Konsequenz.** Dieser Grenzfall erhaelt die Selbstkraft,
liefert unterhalb der Schranke aber keine zwei langlebigen
Spuren; die Positivkontrolle oberhalb ist nur Einzelbewegung.
Der gemischte suprakritische Bereich und andere Zustandsvariablen
sind damit nicht ausgeschlossen. Ein neuer Lauf braucht dort
eine konkrete Vorhersage fuer eine unabhaengige B-Antwort.
Die [festen Kontrollen](../../tests/test_fifo_finite_feedback_collapse.py)
pruefen Bilanz, diskrete Schranke und die Abstandsschaetzung.
