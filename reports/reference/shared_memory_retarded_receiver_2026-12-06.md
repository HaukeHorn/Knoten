# Laufzeit und lokale Speicherantwort bei unveraendertem Empfaenger

Stand: 2026-12-06. Tangentialer Test am
[3D-Referenzmodell](shared_memory_rotating_carrier_2026-12-06.md),
kein neuer Modellterm, keine Simulation.

**Ergebnis.** Ein ausschliesslich im lokalen Speicher bei A gesetzter
Stoerimpuls erzeugt in B erst nach der raeumlichen Laufzeit eine
Speicherantwort. Bei abgeglichener Ausstrahlung aus A unterscheidet
sich ihre Vorderkante nachweisbar zwischen einem rotierenden Traeger
in B und dem leeren Medium. Das ist am isolierten Empfaenger
bedingungslos in der Linearisierung gezeigt. Fuer ein vorhandenes
Paar gilt die Formel ebenfalls, sofern sein glatter Hintergrund
bis zur Ankunft existiert und einen B-Kern traegt; dieses Fortbestehen
ist nicht Teil des Nachweises.

## Ein Eingriff in Speicherimpuls, nicht in das Wellenfeld

Linearisiere um einen vorgegebenen glatten Hintergrundzustand $(u,m)$
aus Wellenfeld und lokalem Speicher. Das kann insbesondere das
exakte Einzelprofil in B sein. Schreibe $(v,w)$ fuer die Variationen
von $(u,m)$, $M=(g+h|u|^2)I+2h uu^\top$ und $D$ fuer den anderen
glatten Matrixkoeffizienten. Auf einem endlichen Zeitstreifen mit
beschraenkten Koeffizienten gilt

$$
v_{tt}-c^2\Delta v=Dv+Mw,\qquad
w_{tt}+\Omega^2w=M^\top v .
$$

Die Anfangsvariation ist nur $w_t(0,x)=e\,\delta(x-x_A)$,
mit $e\ne0$. Die Punktquelle bezeichnet einen Antwortkern,
keine endlichenergetische Praeparation. Glatte Pulse mit kleinem
Traeger in A werden durch Superposition im linearisierten Problem
erfasst. Insbesondere aendern solche Pulse keine Cauchy-Daten nahe B
und verlangen nach dem Start keinen aeusseren Antrieb. Bei den
gemeinsam rotierenden Anfangsgeschwindigkeiten des
[Paarvergleichs](shared_memory_rotating_pair_flux_2026-12-06.md)
koennen zwei Pulse $\pm\delta m_t$ entlang der lokalen Amplitude
gewaehlt werden: Sie haben dieselbe Anfangsenergie, weil
$m_t=\omega Jm$ senkrecht zur Variation steht, und dieselbe
Anfangsladung, weil $m\wedge\delta m_t=0$.

## Der beobachtbare Koeffizient an der Vorderkante

Seien $d=|x_B-x_A|>0$, $t_*=d/c$ und $s=t-t_*$. Setze
$M_A=M(0,x_A)$ und $M_B=M(t_*,x_B)$. Fuer $t<t_*$ ist die
Antwort in B null. Fuer $s\downarrow0$ gilt

$$
v(t,x_B)=\frac{s}{4\pi c^2 d}M_A e+O(s^2),\qquad
w(t,x_B)=\frac{s^3}{24\pi c^2 d}M_B^\top M_A e+O(s^4).
$$

Zur Herleitung eliminiere $w$ mit dem lokalen Oszillatorkern
$S(t)=\mathbf1_{t\ge0}\sin(\Omega t)/\Omega$. Sein freier Anteil
ist $S(t)e\,\delta(x-x_A)$. Der erste Wellendurchgang mit
$G(t,x)=\delta(t-|x|/c)/(4\pi c^2 |x|)$ liefert an B direkt
$S(s)M(s,x_A)e/(4\pi c^2d)$. Die uebrigen Wege haben mindestens
eine weitere Wellenfaltung. Die Identitaet

$$
(G*G)(t,x)=(8\pi c^3)^{-1}\mathbf1_{t\ge |x|/c}
$$

folgt durch Anwenden des Wellenoperators auf die rechte Seite
und retardierte Eindeutigkeit. Sie ist die flache Riesz-Faltung;
vgl. [Baer, Ginoux und Pfaeffle, Abschnitt 1.2](https://arxiv.org/abs/0806.1036).
Mit beschraenkten Koeffizienten wird der erste Zusatzweg durch
die Faltung dieser Stufe mit der anfaenglich linearen Anregung
$|S(t)|\le t$ beschraenkt, also durch $C s^2$.
Die lokale Speicher-Rueckkopplung fuegt nur eine weitere
kausale Zeitfaltung hinzu. Bei weiteren Duhamel-Iterationen wird
die Zeit seit der Vorderkante nie groesser (Dreiecksungleichung
im Kegel). Die raeumliche Masse von $G(t,\cdot)$ ist $t$;
die restliche Volterra-Reihe ist somit auf festem Streifen
summierbar und bleibt $O(s^2)$. Schliesslich liefert die
Zeitfaltung im Empfaenger
$\int_0^s(s-\tau)\tau\,d\tau=s^3/6$.

## Kontrolle gegen einen bloss durchlaufenden Puls

Im leeren Medium gilt $M_B=gI$. Gleiche den ausgesandten
Vorderkantenvektor $M_Ae$ in beiden Vergleichen ab (bei leerem
Sender durch Wahl des Impulses $M_Ae/g$). Dann ist der
fuehrende Term in $v$ gleich. Im Speicher von B ist die
Differenz jedoch proportional zu

$$
(M_B^\top-gI)M_Ae
=h\big(|u(t_*,x_B)|^2 I+2u(t_*,x_B)u(t_*,x_B)^\top\big)M_Ae .
$$

Bei $h>0$ und $u(t_*,x_B)\ne0$ ist sie fuer jede nichtnullige
Anregung von null verschieden; bei $h=0$ verschwindet dieser
fuehrende Kontrast exakt. Waehle ein skalares Readout
als Projektion auf diesen Differenzvektor. Die strikte
Differenz bleibt bei hinreichend enger glatter Mittelung in A
und in einer B-Kernregion nach der Ankunft erhalten: Der
Koeffizient ist stetig und der Rest eine Potenz kleiner auf
einem hinreichend kleinen Fenster hinter den Vorderkanten.
Die beiden A-Pulse haben dabei jeweils dasselbe B als
Anfangszustand; der leere Empfaenger ist eine separate Kontrolle.

Das ist eine kausale lokale Speicher-Suszeptibilitaet,
kein Nachweis von Netto-Ladungstransfer zwischen zwei langlebigen
Traegern. Insbesondere ist der $1/d$-Faktor eines einlaufenden
Pulses keine statische $1/d$-Wechselwirkung. Fuer den vollen
Paartest fehlen eine zugleich getrennte und bis zur Ankunft
kontrollierte Zweikern-Praeparation sowie ein Signal in einer
Koordinate des bleibenden B-Kerns nach Abzug der direkten Welle.

Die [lineare Phasenspur](shared_memory_receiver_phase_record_2026-12-06.md)
zeigt am isolierten Empfaenger ein nichtverschwindendes lokales
Zeitmittel bei abgeglichenen Anfangsimpulsen. Sie setzt noch keinen
zweiten dynamischen Traeger in A voraus.

Der [Zwei-Kern-Test bis zur Signallaufzeit](shared_memory_two_carrier_arrival_2026-12-06.md)
schliesst die bedingte Fortsetzungsfrage fuer dieses Zeitfenster und
vergleicht den lokalen Empfaenger mit demselben Sender ohne B.
Ein bleibender relativer Zustand des Paars bleibt offen.
