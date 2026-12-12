# Welche statische Quelle liefert die ungestoerte FIFO-Bahn?

Stand: 2026-11-29. Analytische Gegenkontrollen am
[Galilei-Fuenfeck](fifo_restored_pentagon_2026-11-29.md),
nach dem [reinen Modenpaar](fifo_pentagon_mode_pair_2026-11-29.md).
Kein neuer Paar- oder Feldlauf.

**Ergebnis.** Ein linearer Alterskontrast mit Summe
null hat auf der exakten Bahn keine statische
Quelle, auch keine hoeheren statischen Multipole.
Positive Formgroessen bleiben im Mittel uebrig,
skalieren aber anders als die Traegheit.
Die standardmaessige Massendichte liefert einen
nichtverschwindenden Monopol, weil ihre Gewichte
als mechanische Massen vorgegeben sind. Selbst
hier fehlt am Write der endliche lokale Transport.

## 1. Alterskontrast: ein Filter ohne statischen Anteil

Sei $\theta=2\pi/5$, $T$ die nominelle Flugzeit,
und $s\in[0,T)$ die Zeit nach dem letzten Write.
Im Schwerpunktsystem sind die drei geschriebenen
Registerpositionen und ihre Geschwindigkeiten
jeweils um $-j\theta$ gedrehte Kopien der
juengsten. Die freien Register haben waehrend
des Fluges dieselbe Balancefrequenz. Die
veraenderte Speichermode ist auf der ganzen
Nennbahn null und der relative Kopf-Traeger-Modus
hat keine Registerkomponente. Daher gilt auch
zwischen den Cuts $y_j(s)=R_{-j\theta}y_0(s)$.
Nach jedem Write dreht sich der Ausgangszustand
um $\theta$. Auf der periodischen Fortsetzung
ist folglich $y_j(t)=y_0(t-jT)$, mit derselben
Relation fuer die Geschwindigkeiten.

Sei $f$ irgendein auf allen Altersplaetzen
gleiches raeumliches Profil. Fuer den
linearen Kanal $\rho_w(x,t)=\sum_jw_j f(x-y_j(t))$
hat jeder zeitliche Fourierkoeffizient ueber
die Periode $5T$ den Faktor

$$
A_\ell=\sum_{j=0}^2w_j e^{-2\pi i\ell j/5}
$$

gegenueber dem juengsten Register.
Fuer $\ell=0$ ist $A_0=\sum_jw_j$.
Daher verschwindet fuer einen Alterskontrast
mit Summe null die **gesamte** gemittelte
Dichte als Funktion von $x$, nicht nur ihr
Integral. Alle Harmonischen mit $\ell=0$
modulo fuenf fallen aus; andere koennen
bleiben. Umgekehrt haben alle Altersprofile
mit gleicher Gewichtssumme dieselbe
statische Quelle. Das ist ein exakter
Zeitverschiebungsbefund, kein Fit im Fernfeld.
Er braucht weder eine rotationssymmetrische
Probe noch eine Aussage ueber gestoerte
Bahnen oder nichtlineare Mischungen der
Altersplaetze.

Ein linearer zeittranslationsinvarianter
Traeger kann im stationaer-periodischen
Regime keine fehlende Nullfrequenz erzeugen.
Ein vorhandener $1/k^2$-Propagator waere
allein also nutzlos fuer den statischen
Alterskontrast. Der [retardierte Skalarvergleich](retarded_scalar_interferometer_2026-11-22.md)
ist ein bereits getrennt getesteter, **gesetzter**
Traeger; er bestimmt keine Quellstaerke.
Methodisch entspricht die Trennung von
Propagator und mikroskopischem Quellformfaktor
der [Matching-Idee von Goldberger und Rothstein](https://arxiv.org/abs/hep-th/0409156).
Hier wird weder deren Gravitation vorausgesetzt
noch aus ihr eine FIFO-Kopplung abgelesen.

## 2. Positive Formgroesse ist nicht traege Masse

Betrachte die Galilei-invariante Formgroesse
$S=\sum_i m_i|q_i-X|^2$. Zerlege den Flug
in relative Bewegung $d(t)=d_+\cos t+v_+\sin t$
und die Balancekoordinaten, die in $T$ genau
eine volle Periode durchlaufen. Das mittlere
Quadrat jeder Balancekoordinate ist die halbe
Summe der Anfangsamplitude zum Quadrat und der
durch die Frequenz geteilten Anfangsgeschwindigkeit
zum Quadrat. Die relativen Beitraege integrieren
sich mit

$$
\overline{\cos^2 t}=\tfrac12+\frac{\sin(2T)}{4T},\quad
\overline{\sin^2 t}=\tfrac12-\frac{\sin(2T)}{4T},\quad
\overline{\sin t\cos t}=\frac{1-\cos(2T)}{4T}.
$$

Der [Referenzcode](../../experiments/current/reference/fifo_pentagon_source.py)
berechnet dieses kontinuierliche Formmittel, nicht
nur das Schnittpolygon. Es ist strikt positiv.
Durch die fuenffache Rotation ist das gemittelte
zweite Moment in der Ebene isotrop:
$\overline{\sum_i m_i(q_i-X)(q_i-X)^T}
=(\bar S/2)\Pi_\parallel$.
Fuer eine gesetzte Massendichte mit einheitlichem
normiertem Profil $f$ lautet der zentrierte
statische Formfaktor daher

$$
\overline{\widehat{\rho}_M(k)}=\hat f(k)
\left[M-\frac{\bar S}{4}|k_\parallel|^2+O(|k|^4)\right].
$$

Der Dipol verschwindet aufgrund der Massenmitte,
der kubische Term aufgrund der fuenffachen
Rotation und Planaritaet. Der Formbeitrag
ist in Ordnung $k^2$ sichtbar. Der Monopol
$M=\sum_i m_i$ steht bereits in den
positiven Gewichten. Die Bahn erzeugt ihn nicht.
Ein optionaler eigener Quellterm proportional
zu $S(t)$ haette dagegen einen Monopol, aber
nur, weil man diese Kopplung eigens waehlt.
Am treuen Write springt die Groesse um
$\Delta S=2m_b r^2[1-\cos(3\theta)]>0$:
Alle Orte ausser dem Traeger bleiben auf
dem Kreis, der Traeger nimmt den Massenausgleich
auf. Die Energiebilanz am Nenn-Write bleibt
dabei null. Ein positives Zeitmittel ist
kein Nachweis einer konservierten Ladung.

| Fester Vergleich | Traege Masse $M$ | $\bar S$ | Mechanische Energie im Schwerpunktsystem | Rotorenergie |
| --- | ---: | ---: | ---: | ---: |
| $r=0.04,\ M_s=16$ | 2.763932 | 0.006385 | 0.060508 | 4.801764 |
| $r=0.08,\ M_s=16$ | 2.763932 | 0.025539 | 0.242033 | 4.801764 |
| $r=0.04,\ M_s=32$ | 2.763932 | 0.006385 | 0.060508 | 9.603529 |

Die quadratische mechanische Energie und $\bar S$
skalieren als $r^2$. Der Boost aus der Ruhelage
kostet dagegen immer $M|v|^2/2$. Fuer groessere
Rotortraegheit wird $\pi_s=M_sL/T$ einmal
entsprechend vorbereitet. Der gesamte sichtbare
Flug und alle Writes bleiben bei gleichem Radius
exakt dieselben, waehrend die Rotorenergie mit
$M_s$ skaliert. Das ist Nichtidentifizierbarkeit
aus der sichtbaren Bahn in dieser Modellfamilie;
es ist keine Variation einer unbekannten
Traegheit innerhalb desselben festgelegten
Hamiltonians. Die Traegheitsanpassung identifiziert
daher weder ein aus der Form gewonnenes noch
ein universell energieproportionales Quellgewicht.
Die Vergleiche verwenden exakte Bahnen, nicht
eine neue Stabilitaetsbehauptung bei $r=0.08$.

## 3. Globaler Massenerhalt reicht nicht fuer lokale Ausbreitung

Auch beim gesetzten Massengewicht springt die
raeumliche Dichte am Write. Das folgt schon
aus $\Delta S\ne0$; eine gemeinsame zentrierte
Glattung aendert diese Differenz nicht.
Der Flugstrom allein laesst deshalb in der
Kontinuitaetsgleichung einen Term
$\delta(t-t_n)(\rho_M^+-\rho_M^-)$ zurueck.
Die unveraenderte Masse und ihr Schwerpunkt
machen ihn nicht lokal null.

Formal kann man fuer $\Delta q_i=q_i^+-q_i^-$
einen integrierten Strom waehlen:

$$
J_{\rm cut}(x)=\sum_i m_i\Delta q_i\int_0^1
f(x-q_i^- - u\Delta q_i)\,du,\qquad
-\nabla\cdot J_{\rm cut}=\rho_M^+-\rho_M^- .
$$

Er stellt Kontinuitaet als Distribution wieder
her, wenn er mit $\delta(t-t_n)$ multipliziert
wird. Der Massenmittelpunkterhalt gibt
$\int J_{\rm cut}\,dx=0$, aber nicht
$J_{\rm cut}(x)=0$. Der [Fouriertest](../../tests/test_fifo_pentagon_source.py)
prueft beides unabhaengig. Gerade Segmente
sind nur eine Wahl; die Schreibkarte selbst
bestimmt keinen eindeutigen lokalen Strom
und keine endliche Transferzeit.

Ein weiterer Feldbenchmark als Emergenztest
erfordert, dass der Quellport
und ein endlicher, energiebilanzierter
Transport am Write feststehen. Massengewichte
in eine retardierte Gleichung einzusetzen
wuerde diese beiden Luecken nicht schliessen.
