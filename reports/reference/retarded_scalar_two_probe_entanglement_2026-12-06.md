# Ein gemeinsamer Kraft- und Verschraenkungstest mit zwei Bahnqubits

Stand: 2026-12-06. **Gesetzte Quantentheorie als Referenz**,
Fortsetzung des [retardierten Skalarfeldtests](retarded_scalar_interferometer_2026-11-22.md).
Keine native FIFO-Messregel und keine Herleitung von Gravitation.

**Ergebnis.** Dieselbe retardierte skalare Kopplung liefert
eine attraktive Zweigkraft, eine nicht in Einzelphasen
zerlegbare Zweigphase und einen berechenbaren Feldueberlapp.
Vor kausalem Kontakt bleibt der gewaehlte Zweiqubit-Zustand
separabel. Nach Kontakt kann die Phase bei hinreichend
schwacher Kopplung beide Bahnqubits bei erhaltenem
Kontrast verschraenken. Ein rein klassischer lokaler
Mess- und Rueckkopplungskanal besteht diesen Test nicht.

## Ein Feld, vier Zweigkombinationen

Zwei Bahnqubits A und B starten im Produktzustand
$|+\rangle_A|+\rangle_B$. Die Zweige $a,b\in\{0,1\}$ halten
Kugelprofile vom Radius $s$ bei $x_{A,a}$ bzw. $x_{B,b}$.
Die Abstaende $d_{ab}=|x_{A,a}-x_{B,b}|$ sind alle groesser
als $2s$. Jeder Traeger hat in beiden eigenen Zweigen
dieselbe Kopplung $q_A$ bzw. $q_B$. Die Quellen werden
gleichzeitig fuer eine Dauer $T$ eingeschaltet und das
freie masselose Skalarfeld startet im Vakuum.
Die Bahnlabels sind waehrenddessen erhalten.
Einheiten sind $c=\hbar=1$.

Die Quellen eines Zweiges sind lineare Antriebe desselben
Felds. Ihr Entwicklungsoperator ist eine Weyl-Verschiebung
mal der Phase $\theta[J]=\tfrac12\int J G_R J$, weil der
Kommutator der linearen Antriebe ein Skalar ist. Mit dem
retardierten 3D-Kern ergibt sich fuer den Kreuzterm

$$
\theta^{\times}_{ab}(T)=\frac{q_Aq_B}{4\pi}
  \left\langle\frac{(T-\ell)_+}{\ell}\right\rangle_{ab},
$$

wobei $\ell$ die Punktabstaende zwischen den beiden
Kugeln durchlaeuft. Die Selbstterme sind lokale Phasen.
Vor $T<\min d_{ab}-2s$ ist der Kreuzterm null. Nach voll
erreichter Signallaufzeit, $T>\max d_{ab}+2s$, wird er
exakt $q_Aq_B(T/d_{ab}-1)/(4\pi)$.
Das zugehoerige statische Zweigpotential ist
$U_{ab}=-q_Aq_B/(4\pi d_{ab})$; seine Ortsableitung gibt
dieselbe Kraft wie die retardierte Feldauslese nach der
Anlaufzeit. Gleiche positive Ladungen sind attraktiv.

Die Differenz, aus der sich alle Einzelqubit-Phasen
herausheben, lautet

$$
\Theta(T)=\theta_{00}+\theta_{11}-\theta_{01}-\theta_{10}
=\frac{q_Aq_B T}{4\pi}
  \left(\frac1{d_{00}}+\frac1{d_{11}}
       -\frac1{d_{01}}-\frac1{d_{10}}\right)
$$

im spaeten Bereich. Beispielsweise geben die vier
kollinearen Orte $0,L,4L,5L$ in der Reihenfolge
$A_0,A_1,B_0,B_1$ den geometrischen Faktor $-1/(30L)$.
Ein nichtverschwindender Kraftreadout allein garantiert
diesen gemischten Kontrast nicht. Das ist der
Zweiqubit-Pruefgedanke in den Vorschlaegen von
[Bose et al.](https://doi.org/10.1103/PhysRevLett.119.240401)
und [Marletto und Vedral](https://doi.org/10.1103/PhysRevLett.119.240402);
hier ist das Vergleichsfeld ein Skalar, keine
linearisierte Tensorgravitation.

## Feldueberlapp und exaktes Separabilitaetskriterium

Nach Ausspuren des Felds ist ein Matrixelement proportional
zu $\exp[i(\theta_{ab}-\theta_{a'b'})-\Gamma_{ab,a'b'}]$.
Die Feldamplituden sind additiv in A und B. Ihr Skalarprodukt
ist reell: Bei gleicher Zeitform und reellen Ortsprofilen
heben sich die Imaginaerteile fuer $\mathbf k$ und
$-\mathbf k$ auf. Mit den Felddifferenzen $u_A,u_B$
zwischen den je zwei Armen ist

$$
\Gamma_{ab,a'b'}=\tfrac12
     \|(a-a')u_A+(b-b')u_B\|^2.
$$

Der Betrag ist damit genau der einer Mischung korrelierter
lokaler Gaussphasen. Ohne gemischte kohaerente Phase
erzeugt diese Mischung keine Verschraenkung. Insbesondere
ist das Paar vor kausalem Kontakt in diesem
phasenreinen Modell nicht verschraenkt; das ist kein
allgemeiner Ausschluss von Vakuum-Entanglement-Harvesting
mit anderen Kopplungen. Zur engen Nachbarliteratur
siehe [Gallock-Yoshimura und Tjoa](https://arxiv.org/abs/2507.13438).

Bei $\Theta=\pi$ modulo $2\pi$ koennen drei Zweigphasen
lokal auf null gebracht werden; der verbleibende Zweig
hat ein Minuszeichen. Setze
$v_A=e^{-\|u_A\|^2/2}$, $v_B=e^{-\|u_B\|^2/2}$ und
$v_\pm=e^{-\|u_A\pm u_B\|^2/2}$.
In symmetrischen und antisymmetrischen Kombinationen
der Basispaare $(00,11)$ und $(01,10)$ hat die mit vier
multiplizierte partielle Transposition zwei Bloecke.
Der erste hat Diagonale $1+v_-,1+v_+$ und Kopplung
$v_B-v_A$: Er ist positiv. Der zweite hat Diagonale
$1-v_-,1-v_+$ und Kopplung $v_A+v_B$. Nach
[Peres](https://arxiv.org/abs/quant-ph/9604005) und
[Horodecki et al.](https://arxiv.org/abs/quant-ph/9605038)
ist der Zweiqubit-Zustand deshalb genau dann verschraenkt,
wenn

$$
(v_A+v_B)^2>(1-v_+)(1-v_-) .
$$

Die Einzelarm-Dephasierungen $\|u_i\|^2/2$ benutzen das
bereits hergeleitete Kugelprofil-Integral. Sie bleiben
uniform in $T$ beschraenkt, weil bei kleinen Wellenzahlen
die gleichen Gesamtladungen der beiden Arme sich
aufheben und das endliche Profil die hohen
Wellenzahlen unterdrueckt. Per Cauchy-Schwarz gilt die
Schranke auch fuer die beiden gemischten Sichtbarkeiten.
Skaliere $q_A,q_B$ gemeinsam mit einem kleinen Faktor.
Bei nichtnulligem geometrischem Kontrast liegt die erste
spaete Haltezeit fuer $|\Theta|=\pi$ invers quadratisch
in diesem Faktor, waehrend die Dephasierung uniform
quadratisch klein bleibt. Das liefert eine exakte
Verschraenkungs-Positivkontrolle ohne Phasen- oder
Sichtbarkeitsfit.

## Was ein Memory-Kandidat liefern muesste

Eine klassische FIFO-Historie darf in einem
Mess-und-Rueckkopplungsvergleich lokale Operationen
steuern. Bei separablen Eingaben und ohne zusaetzliche
Quantenressource bleibt die Ausgabe dann separabel:
Bedingt auf jedes klassische Protokoll bleiben die
Operationen lokal, und das Mitteln ist eine konvexe
Mischung. Ein koharent implementierter Operator
$U(\widehat x_A,\widehat x_B)$ waere dagegen bereits
eine gemeinsame Quantenoperation, keine klassische
FIFO-Lesevorschrift. Ein enger physikalischer Vergleich
ist das [klassische Messkanalmodell von Kafri et al.](https://doi.org/10.1088/1367-2630/16/6/065020).

Damit lautet der gemeinsame Test: Dieselbe Kopplung
muss Kraft, retardierte gemischte Phase **und** den
erhaltenen Kontrast festlegen. Im quantisierten
Skalarvergleich sind Feld, Ortsdimension,
Quantenregel und vorgegebene Armprofile Inputs.
Weder dynamische Materie noch universelle
Massenkopplung, Einstein-Dynamik oder Verschraenkung
aus nativer Memory folgen daraus. Die
[feste Referenzrechnung](../../experiments/current/reference/retarded_scalar_interferometer.py)
und ihre [Kontrollen](../../tests/test_retarded_scalar_interferometer.py)
verwenden nur Quadraturen und die $4\times4$-Dichtematrix.
