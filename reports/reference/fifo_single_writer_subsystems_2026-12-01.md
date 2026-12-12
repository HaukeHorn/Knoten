# Was ein einzelner FIFO-Schreiber mit zwei Teilspuren leisten kann

**Fortsetzung:** [Getrennte Ortspraeparation](fifo_local_preparation_obstruction_2026-12-01.md).

Stand: 2026-12-01. Analytischer Test der unveraenderten
[Einzelregel](../../docs/reference/operational_contract.md).
Kein Ziellauf, keine geteilte Historie als neue Modellregel.

**Ergebnis.** Zwei disjunkte Teile derselben Spur haben
keine zwei gleichzeitigen lokalen Schreibkanaele. Der
gemeinsame Schreiber erzeugt sogar Antikorrelation der
frischen Eintraege, ohne eine Paarwechselwirkung zu
definieren. Zeitlich gestaffelte Erneuerung ist nicht
generell ausgeschlossen, aber Reisezeit und Vergessen
setzen ihr eine quantitative Grenze.

## Ein frischer Eintrag, nicht zwei

Die Regionen $A$ und $B$ seien fest und disjunkt.
Die lokale Spur besteht aus gespeicherten
Punktzentren in der jeweiligen Region, vor etwaiger
Gaussglaettung. Ein Update mit neuem Kopf $x'$ und
nichtnegativen Altersgewichten $w_j$ liefert in $A$

$$
\rho_A'=\sum_{j=0}^{H-2}
w_{j+1}\mathbf1_A(y_j)\delta_{y_j}
+w_0\mathbf1_A(x')\delta_{x'} .
$$

Bedingt auf die ganze alte Historie ist der erste
Term fest. Nur die Region mit $x'$ bekommt eine
neue Ablage; in der anderen werden vorhandene Punkte
nur anders gewichtet oder ausgeschieden. Bei
geometrischen Gewichten ist das im inaktiven Bereich
Multiplikation mit dem Retentionsfaktor, abgesehen
vom endlichen ausgeschiedenen Rand. Ein beliebiger
Glattkern mit raeumlichen Auslaeufern kann dagegen
beide **Messsignale** beruehren; er erzeugt dadurch
keinen zweiten gespeicherten Punkt.

Fuer die frischen Gewichte
$I_R=w_0\mathbf1_R(x')$ gilt $I_A I_B=0$.
Bei bedingten Eintrittswahrscheinlichkeiten
$p_A,p_B$ ist damit

$$
\operatorname{Cov}(I_A,I_B\mid\text{alter Zustand})
=-w_0^2p_Ap_B .
$$

Das ist eine Kontrollvorhersage ohne Paarkraft.
Wenn beide Regionen und auch ihr Aussengebiet
positive Wahrscheinlichkeit haben, ist die
bedingte Kovarianzmatrix sogar vollen Rangs.
Weder Antikorrelation noch Kovarianzrang zwei
belegen hier zwei unabhaengige Quellen. Dies
schliesst die unmittelbare Deutung als zwei
getrennt schreibende lokale Teilsysteme aus,
nicht beliebige langsamere oder nichtlokale
Zustandszerlegungen.

## Zeitlich gestaffelte Erneuerung

Sei $D=\operatorname{dist}(A,B)>0$ und
$|x_{n+1}-x_n|\le v$ mit $v>0$.
Eine Querung braucht mindestens
$m=\lceil D/v\rceil$ Schritte.
Angenommen, beide Regionen enthalten bei endlichem $H$ dauerhaft
Spurpunkte. Dann muss jede Region unendlich oft
besucht werden. Betrachte einen Besuch in B
zwischen dem letzten A-Besuch davor und dem
ersten danach. Diese beiden A-Besuche haben
Abstand mindestens $2m$. Unmittelbar vor der
Rueckkehr sind damit alle A-Punkte mindestens
$2m-1$ Updates alt. Analog fuer B. Die
notwendigen Bedingungen lauten:

$$
2\lceil D/v\rceil\le H,\qquad
M_{\min}\le\sum_{j=2m-1}^{H-1}w_j
$$

wenn beide Teilspuren staendig mindestens
das lokale Gewicht $M_{\min}>0$ tragen sollen.
Der leere Summenrest ist null. Bei den nativen
unnormierten Gewichten $w_j=(1-q)q^j$ folgt
$M_{\min}\le q^{2m-1}$, auch im unendlichen
Fenster bei festem $q<1$: Positives lokales
Mindestgewicht erfordert dort ebenfalls
wiederholte Besuche.
Bei nachtraeglicher Finite-H-Normierung ist
der exakte Summenrest entsprechend zu normieren.
Die bekannte Wiederbesuchszeit in der
[Patrouillenliteratur](https://arxiv.org/abs/1202.5619)
ist hier nur die kinematische Analogie; der
Altersrest folgt aus der FIFO-Schreibregel.

Im rauschfreien Driftmodell kann man beispielsweise
$v=\eta(\sum_j w_j)\sup|\nabla K|$ einsetzen,
sofern der Gradient beschraenkt ist. Bei unbeschraenktem
Gaussrauschen ist die Schranke nicht global fast
sicher. Auf einem festen Fenster mit $N$ Schritten
gilt sie etwa mit Wahrscheinlichkeit mindestens
$1-\delta$, wenn man zum Driftmaximum
$\varepsilon\sqrt{2d\log(2dN/\delta)}$ addiert:
Gaussschwanzabschaetzung je Koordinate und
Vereinigungsabschaetzung. Das ist keine Aussage
ueber ewige Stabilitaet oder eine fundamentale
Signalgeschwindigkeit.

Die [synthetischen Kontrollen](../../tests/test_fifo_local_subsystems.py)
zeigen die Schaerfe fuer blosse Besetzung:
$0,1,2,1,\ldots$ mit Einzelschrittschranke eins
erhaelt beide Punktregionen bei $H=4$,
nicht bei $H=3$. Das ist eine vorgegebene Folge,
keine Loesung der Kraftgleichung und keine
Paarbildung. Dieselben Tests trennen Altersrest
und Kovarianz von physikalischem Austausch.

## Konsequenz fuer die Paarfrage

Zwei Maxima in einer geglaetteten Spur genuegen
nicht als Nachweis zweier Knoten. Ein Kandidat
innerhalb **derselben** Regel muesste zuerst zwei
lokal erneuerte, hinreichend langlebige Teilspuren
zeigen; danach waeren gezielt getrennte
Anfangsvariationen und eine ueber die blosse
Schreibexklusivitaet hinausgehende Antwort zu
pruefen. Diese Schranke begruendet keinen neuen
Ziellauf und waehlt keinen gemeinsamen Speicher
fuer zwei getrennte Kopien.

Der bekannte [native L3-Kreis](../../docs/reference/rotating_wave_foundation.md)
ist dazu noch kein Kandidat: Bei festgehaltenem
Schwerpunkt und fester Form wird seine Nennfamilie
durch eine gemeinsame Rotationsphase parametrisiert.
Zwei Ablesungen auf dieser Familie koennen daher
nicht unabhaengig phasenpraepariert werden. Das
betrifft die vorbereitete Nennfamilie, nicht
alle moeglichen gestoerten oder anderen Bahnen.
