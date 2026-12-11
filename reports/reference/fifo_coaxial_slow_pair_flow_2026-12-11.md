# Schwankender Abstand und Phase: kein Ruecklauf im langsamen Paarfluss

Stand: 2026-12-11. Fortsetzung der
[festen Phasen- und Driftbilanz](fifo_coaxial_drift_phase_lock_2026-12-11.md).
Dieselbe rauschfreie kontinuierliche Zweischreiber-Referenz,
ohne neue Kraft oder Zieltrajektorie.

**Ergebnis.** Auch wenn Abstand und relative Phase laufend
reagieren duerfen, kehrt das Paar im fuehrenden gemittelten
koaxialen Fluss nicht wieder: Ein Verhaeltnis aus Phase und
Abstand waechst strikt. Der Fluss ist auf beschraenkten langsamen
Zeitfenstern aus der vollen Regel ableitbar. Das ist kein
Ausschluss aller Paare bei endlicher Kopplung oder mit
verkippenden Achsen.

## Langsame Variablen aus den Einzelkreisen

Fixiere den [orbital stabilen Einzelkreis](fifo_free_circle_continuum_2026-12-03.md)
mit Radius $R>0$ und kleiner positiver Frequenz $\omega$.
Betrachte zwei solcher vorbereiteten Kreise bei schwachem
gegenseitigem Readout $\gamma g$, mit anfaenglich koaxialen
Zentren, parallelen Ebenen und gleichem Umlaufsinn.
Schreibe $D$ fuer den axialen Centerabstand und $\theta$
fuer die Phase von A minus die Phase von B. Anders als bei
der starren Vorlage sind $D$ und $\theta$ jetzt dynamisch.
Gewaehlt wird zuerst $\omega$, dann $\gamma\downarrow0$.

Bei $\gamma=0$ nimmt der konstante Kreuzread im mitrotierenden
Rahmen die Rolle eines stationaeren Terms der ersten Variation
ein. Die neutralen axialen Center- und planaren Phasenrichtungen
haben die Antwortnenner

$$
m_n=D_n'(0),\qquad m_p=L D_p'(0)e_2,\qquad
L=(1,-a_r/a_t),\quad (a_r,a_t)=\partial_R\mathcal F .
$$

$\mathcal F$ ist das ebene Einzelkreisresiduum.
Die Nenner kommen aus einem linear wachsenden neutralen
Anteil: Fuer $t u$ in einer Nullrichtung des
charakteristischen Blocks $D(0)$ ist sein konstanter
Beitrag $D'(0)u$. Eine konstante Formkorrektur
traegt $D(0)$ mal ihre Amplitude bei und faellt nach
Projektion auf den linken Nullvektor weg. In der
Phasenrichtung entspricht $u=R\dot\theta_i e_2$
der Winkelaenderung des jeweiligen Kopfes.

Setze $N_e=(N_\omega(\theta)+N_\omega(-\theta))/2$,
den geraden Teil der
[axialen Kreuzantwort](fifo_coaxial_pair_phase_constraint_2026-12-11.md).
Sei $C^-$ die halbe Differenz der ebenen Kreuzresiduen,
einschliesslich $g$, wie im
[Drift- und Phasentest](fifo_coaxial_drift_phase_lock_2026-12-11.md).
Die gemittelten Raten erster Ordnung in $\gamma$ sind

$$
\dot D=-\frac{2\gamma gD N_e}{m_n},\qquad
\dot\theta=-\frac{2\gamma L C^-}{R m_p}.
$$

Der axiale **Mittelpunkt** ist dabei nicht festgehalten.
Seine Rate nimmt den ungeraden Teil der axialen
Kreuzantwort auf und faellt in der Differenz weg.
Die in der Ebene liegenden Translationen sowie die
Kippmoden haben mitrotierende Exponenten $\pm i\omega$.
Die dort konstante Kraft liefert in einer vollen Periode
keine saekulare Projektion auf diese Moden, weil das
Integral von $e^{\pm i\omega t}$ null ist. Der koaxiale
Fluss ist deshalb in der **ersten Mittelung** ein
invarianter Schnitt, nicht als exakte Geometrie im
ungekuerzten gekoppelten System eingesetzt.

## Eine streng wachsende Groesse

Setze $d=D/(R\omega)$, $\tau=\theta/\omega$,
$T=\gamma t/\omega^2$. Auf beschraenkten Bereichen in
$d,\tau$ geben die Altersintegrale

$$
gN_e=\frac{d^2+\tau^2-10}{6}+o(1),\qquad
\frac{L C^-}{R\omega^2\tau}=\frac{12-d^2}{6}+o(1).
$$

Hier wurde die axiale Nullbedingung **nicht** eingesetzt.
Der zweite Quotient ist auch bei $\tau=0$ stetig;
Ungeradheit und die gleichmaessige Ableitung der
Taylorentwicklung liefern den Grenzwert dort.
Mit $m_n\sim4\omega^2/3$ und $m_p\sim-4\omega^3$
lautet der Grenzfluss

$$
\frac{dd}{dT}=\frac d4(10-d^2-\tau^2),\qquad
\frac{d\tau}{dT}=\frac{\tau}{12}(12-d^2).
$$

Fuer $d>0,\tau\ne0$ folgt exakt

$$
\frac{d}{dT}\log\frac{|\tau|}{d^{1/3}}
=\frac{2+\tau^2}{12}>0 .
$$

Auch bei festem hinreichend kleinem $\omega$ bleibt
das Vorzeichen im gemittelten Fluss auf einem gegebenen
beschraenkten Bereich erhalten. Die erste Rate hat
**exakt** den Faktor $d$, die zweite **exakt** den
Faktor $\tau$ nahe null, und die durch diese Faktoren
geteilten Fehler sind dort uniform $o(1)$.
Es gibt also keine periodische Aenderung von Phase und
Abstand in diesem Fluss. Bleibt die Phase beschraenkt,
muss der Abstand gegen null gehen oder die Bahn den
Bereich der Reduktion verlassen. Die Symmetrielinie
$\tau=0$ enthaelt den in relativer Phase instabilen
gleichphasigen Ast, keinen zyklischen Rettungsweg.
Die [festen Quadraturen](../../tests/test_fifo_free_circle_continuum.py)
pruefen die Rate auch abseits axialer Kraftbalance. Sie
pruefen Koeffizienten, nicht eine numerische Paarbahn.

## Wie weit die Ableitung in die volle Regel reicht

Bei festem $\omega>0$ haben die ungekoppelten
Kreisfamilien im Gauss-Memory-Hilbertraum eine stabile
transversale Luecke. Fuer die Zeitabbildung ueber eine
feste Zahl voller Perioden kann man daher auf kompakten
Teilen der Paarfamilie Koordinaten $(y,z)$ waehlen:
$y$ beschreibt die Kreisparameter, $z$ die durch die
stabile Spektralprojektion bestimmte Abweichung.
Bei $\gamma=0$ bleibt $y$ unveraendert auf der Familie,
und der lineare stabile Anteil geht nicht in $y$ ein.
Nach hinreichend vielen Perioden waehlt man die
Zeitabbildung so, dass die stabile Ableitung strikt
kontrahiert. Die Schranken sind uniform auf dem
kompakten Koordinatenstueck bei festem $\omega$.

Die Feldgleichung in dieser Darstellung ist glatt.
Die gestoerte Zeitabbildung behaelt deshalb vor dem
Austritt aus dem Koordinatenstueck $z=O_\omega(\gamma)$
fuer einen vorbereiteten Start. In $y$ hat sie den
ersten Zuwachs $\gamma$ mal die ueber die Perioden
integrierte tangentielle Projektion, mit Fehler
$O_\omega(\gamma^2)$ pro solchen Block.
Das folgt aus der Variationsgleichung und aus dem
fehlenden linearen $z$-Term bei $\gamma=0$.
Die Iteration ist eine Euler-Approximation dieses
Mittelwertflusses; Gronwall gibt auf beschraenkten
langsamen Zeitfenstern Konvergenz. Zum Standardargument
der periodischen Mittelung siehe
[Sanders, Verhulst und Murdock, Kapitel 2](https://doi.org/10.1007/978-0-387-48918-6).
Hier sind die stabile transversale Luecke und die
Projektion des konkreten Speicherreads die besonderen Inputs.

**Entscheidung.** Keine weitere Suche nach einem
schwach gekoppelten Paar, dessen langsame Dynamik nur
aus koaxialem Abstand und relativer Phase besteht.
Ein neuer aussichtsreicher Kandidat muesste eine
zusaetzliche Form- oder Kippdynamik auf derselben
Zeitskala aus der Regel ableiten. Die Rechnung
entscheidet weder Torkeln ausserhalb dieses Schnitts
noch deutlich staerkere Kopplung oder die Stabilitaet
ueber Zeiten jenseits der kontrollierten Mittelung.
