# Der konstante Axialabstand legt die Kreisphasen fest

Stand: 2026-12-11. Analytischer Anschluss an den
[Kreisvergleich mit geteiltem Readout](fifo_shared_read_circle_pair_2026-12-06.md).
Zwei Schreiber und ihr gemeinsamer Kernel sind im Vergleich Inputs.
Kein Ziellauf, keine Anpassung des Kernels und kein Ausschluss anderer
Paargeometrien.

**Ergebnis.** Zwei koaxiale Kreise mit festen, verschiedenen Zentren
und positiven Radien koennen in dieser kontinuierlichen Regel nur mit
derselben vorzeichenbehafteten Frequenz umlaufen. Dann kann ihre relative
Phase nur null oder $\pi$ sein. Das gilt auch bei verschiedenen Radien
und ist ein Existenzhindernis, nicht bloss eine Stabilitaetsgrenze.
Nahe dem schon untersuchten langsamen Einzelkreis liefert deshalb
weder ein kleiner konstanter Phasenversatz noch entgegengesetzter
Umlaufsinn ein stabiles koaxiales Paar.

## Ein gemeinsames axiales Kraftprofil

Schreibe die beiden Bahnen in den parallelen Ebenen als
$x_A(t)=R_A e(\omega_A t+\theta_A)+z_A e_3$ und
$x_B(t)=R_B e(\omega_B t+\theta_B)+z_B e_3$, mit
$e(\phi)=(\cos\phi,\sin\phi,0)$,
$R_A,R_B>0$ und $D=|z_A-z_B|>0$. Mindestens eine Frequenz ist
nicht null; zwei ruhende Koepfe sind kein Kreisumlauf. Jeder Selbstread
hat exakt null Axialkraft. Die beiden nichtverschwindenden
Kreuzkopplungen lesen mit derselben exponentiellen Retention
$e^{-s}$ und dem radialen Kraftfaktor

$$
\varphi(d)=-e^{-\ell_r d^2/2}+b e^{-\ell_a d^2/2},
\qquad \ell_r>\ell_a>0,\quad b>0.
$$

Setze $f(\phi)=\varphi(\sqrt{D^2+R_A^2+R_B^2-2R_A R_B\cos\phi})$
und

$$
N_\nu(\phi)=\int_0^\infty e^{-s}f(\phi+\nu s)\,ds,
\qquad \nu N_\nu'=N_\nu-f .
$$

Die Identitaet folgt durch partielle Integration in $s$.
Die $2\pi$-periodische Funktion $f$ ist gerade. Auf $[0,\pi]$
hat sie hoechstens einen Vorzeichenwechsel: Der Quadratabstand
waechst streng und das Vorzeichen von $\varphi(d)$ ist das von
$b-\exp[-(\ell_r-\ell_a)d^2/2]$. Weil die Radien positiv und
die Breiten verschieden sind, ist $f$ nicht identisch null.

Sei $\psi(t)=(\omega_A-\omega_B)t+\theta_A-\theta_B$.
Die axialen Kreuzkraefte sind, bis auf ihre
nichtverschwindenden Vorfaktoren, $N_{\omega_B}(\psi(t))$
und $N_{\omega_A}(-\psi(t))$. Beim festen Axialabstand
muessen beide fuer jedes $t$ verschwinden.

## Keine Gegenrotation und keine Zwischenphase

Bei $\omega_A\ne\omega_B$ durchlaeuft $\psi(t)$ den ganzen
Kreis. Damit muesste $N_{\omega_B}$ identisch null sein,
also nach der Identitaet auch $f$. Das ist ausgeschlossen.
Dies betrifft insbesondere entgegengesetzten Umlaufsinn,
nicht die Moeglichkeit eines zeitlich variablen Abstands.

Bei derselben nichtverschwindenden Frequenz $\omega$ und
Phase $0<\theta<\pi$ muessten $N_\omega(-\theta)$ und
$N_\omega(\theta)$ zugleich null sein. Auf wenigstens
einem der beiden Kreisbogen zwischen diesen Punkten hat
$f$ ein festes, nichtverschwindendes Vorzeichen im Inneren:
Liegt der Vorzeichenwechsel innerhalb von $(-\theta,\theta)$,
nimmt man den komplementaeren Bogen, sonst den inneren.
An einem Wechsel genau am Rand kann man ebenfalls einen
Bogen mit festem Vorzeichen waehlen. Fuer $\theta=0$ oder
$\pi$ sind die zwei Nullstellenbedingungen dagegen identisch.
Auf dem gewaehlen Bogen gilt

$$
(e^{-\phi/\omega}N_\omega(\phi))'
=-\omega^{-1} e^{-\phi/\omega}f(\phi).
$$

Der gewichtete Wert kann wegen der strikten Monotonie auf
diesem Bogen nicht an beiden Enden null sein. Damit sind
alle echten Zwischenphasen ausgeschlossen, auch wenn sie
mit der Frequenz gegen null schrumpfen. Unterschiedliche
positive Kreuz-Gains aendern an diesem axialen Test nichts;
verschiedene Kreuzkernel oder verschiedene Retentionsraten
sind nicht erfasst.

## Konsequenz nahe der untersuchten langsamen Bahn

**Gegenphase.** Schreibe fuer $\theta=\pi$ den von $D$
freien Anteil der beiden Gaussintegrale als $U_r^\pi,U_a^\pi$.
Eine axiale Nullstelle verlangt
$b=e^{-(\ell_r-\ell_a)D^2/2} U_r^\pi/U_a^\pi$.
Beim langsamen Fortsetzungsregime mit $R_A,R_B\to R>0$
geht der Quotient gegen $e^{-2(\ell_r-\ell_a)R^2}<1$,
waehrend der eingefrorene Einzelkreis-Gain $b\to1$ geht.
Der weitere Faktor ist hoechstens eins. Das schliesst
den Gegenphasenast in dieser Umgebung aus, nicht bei
beliebiger Frequenz und beliebigen Gains.

**Gleichphase.** Bei gleicher Phase sind die ebenen
Kreisresiduen beim Austausch der Radien vertauscht.
Ihre Differenz verschwindet fuer $R_A=R_B$ und ist daher
$(R_A-R_B)$ mal einem stetigen Vektor. Bei verschwindender
Kreuzkopplung ist dieser Vektor am Einzelkreis die
Radiusableitung seines Residuals, nicht null, weil die
Radius-/Frequenz-Jacobi-Matrix dort invertierbar ist.
Fuer hinreichend kleine Kreuzkopplung bleibt der Vektor
in einer Umgebung des Paarastes von null getrennt.
Somit haben koaxiale Fortsetzungen dort gleiche Radien.
Der bereits berechnete gleichphasige Ast hat eine
[wachsende relative Phase](fifo_shared_read_circle_pair_2026-12-06.md#abstand-und-phase-muessen-separat-geprueft-werden);
eine leicht asymmetrische Radiuswahl umgeht diesen
Befund nicht.

**Was die feste Achsenlage ausblendet.** Praepariert man bei der
gleichphasigen axialen Nullstelle ein kleines $\theta\ne0$ in beiden
Kreisvorlagen, ist $N_\omega'(0)=-f(0)/\omega\ne0$: Ein Nullmittel
des Vorzeichenprofils setzt $f(0)<0$ voraus. Fuer $z_A-z_B=D$
und gleiche Kreuzstaerke $\gamma g$ aendert sich beim ersten Read
die Geschwindigkeit des axialen Mittelpunkts um
$-\gamma gD N_\omega'(0)\theta+O(\theta^3)$, der Abstand aber
erst in Ordnung $\theta^2$. Eine Phasenstoerung erzeugt also
zunaechst einen **gemeinsamen** axialen Drift. Das ist ein
konkreter Grund, bewegliche Zentren nicht per Ansatz zu
verbieten; der Readout an einer einzelnen Momentaufnahme
beweist keine gemeinsame Helixloesung.
Der [anschliessende Drift- und Phasentest](fifo_coaxial_drift_phase_lock_2026-12-11.md)
prueft den freien konstanten Axialdrift und schliesst ihn
als Rettung des langsamen schwach gekoppelten Astes aus.

**Entscheidung.** Nicht weiter nach einem konstanten
Phasenversatz oder einem gegenlaeufigen Partner in
dieser Kreisfamilie suchen. Interessant bleibt ein
Mechanismus, der **aus der Dynamik** bewegliche Zentren,
nichtkreisfoermige Formen oder einen zeitlich variablen
Paarzustand erlaubt; ihn belegt diese Rechnung nicht.
[Oza et al.](https://doi.org/10.1103/PhysRevFluids.2.053601)
finden bei umlaufenden Walking Droplets Stabilisierung
durch Anpassung der Aufprallphase im gemeinsamen
Wellenbad. Deren Aufprallphase ist kein Ersatz fuer
eine abgeleitete Freiheitsvariable im FIFO.
