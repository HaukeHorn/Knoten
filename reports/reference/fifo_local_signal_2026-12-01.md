# Ein A-auf-B-Signal im Ein-Schreiber-Modell

Stand: 2026-12-01. Anschluss an den
[Persistenztest](fifo_pair_persistence_2026-12-01.md) und den
[B1-Vertrag](../../docs/reference/operational_contract.md).
Unveraenderte Fortsetzung ab kontrollierter Praeparation, keine
Paartrajektorie und kein neuer Aktuator als Modellannahme.

## Ein konkreter Eingriff, zwei verschiedene Messungen

Seien $A,B$ feste Gebiete im Abstand $D>0$. Vergleiche zwei
Praeparationen: Beim letzten Write in A schreibt der Kopf an
$a_+$ oder $a_-$, beide in A. Alle aelteren Eintraege, ihre
Altersgewichte und insbesondere die ganze anfangs in B liegende
Spur sind in beiden Armen gleich. Das ist eine kontrollierte
Anfangswahl, zum Beispiel der Vergleich zweier Werte der
letzten Ortsinnovation. Sie ist kein Beweis, dass A von selbst
eine getrennt kontrollierbare Einheit bildet.
Nach dem Write gilt in jedem Arm nur die native Regel.

Ein **lokales FIFO-Readout** in B liest nur Zeitpunkt, Alter,
Position und Gewicht der tatsaechlich in B gespeicherten
Punkte, auch wenn zu einem Zeitpunkt kein neuer Punkt kommt.
Es sieht weder den Kopf ausserhalb von B noch dort liegende
Punkte oder einen Wert der auf den ganzen Speicher angewandten
Kernelfaltung. Solange der Kopf nicht in B schreibt, besteht
das B-Protokoll ausschliesslich aus vorhersehbarer Alterung und
Loeschung seiner identischen alten Punkte.
Auch danach ist das ganze Protokoll exakt durch die
anfangs in B liegenden altersmarkierten Punkte und die
Liste der spaeteren Writes in B (Zeit und Ort) bestimmt.
Wer diese Liste festhaelt, haelt damit jedes Readout der
lokalen Rohspur fest, nicht bloss ihr Gesamtgewicht.

## Laufzeitgrenze fuer das lokale Signal

Kopple die beiden Fortsetzungen mit denselben frischen
Standardgaussinnovationen $\xi_i$. Die Kopplung aendert
keines der beiden Einzelgesetze. Mit einer uniformen
Driftschranke $|b_n|\le v$ ist in jedem Arm nach $j$ Updates

$$
|x_j-a_\pm|\le jv+\varepsilon\left|\sum_{i=1}^{j}\xi_i\right|.
$$

Wenn bis Zeit $T$ weder der eine noch der andere Kopf in B
ankommt, stimmen die gesamten B-Protokolle exakt ueberein.
Fuer $D>Tv$ muss bereits **eine** Ankunft in einem der Arme
eine Abweichung der gemeinsamen Gauss-Summe von wenigstens
$D-Tv$ aufweisen. Fuer $T\ge1$ und $\varepsilon>0$ folgt

$$
\|\mathcal L(R_B^+) - \mathcal L(R_B^-)\|_{\rm TV}
\le
\min\!\left\{1,\;2d\exp\!\left[
-\frac{(D-Tv)^2}{2d\varepsilon^2T}\right]\right\}.
$$

Hier ist $R_B^\pm$ das **ganze** Protokoll bis $T$, ohne
Auswahl auf Ankunft und ohne Kenntnis der A-Wahl. Die
Ungleichung folgt durch Anwenden der maximalen
Exponentialmartingal-Schranke auf beide Vorzeichen jeder
Koordinate der Gauss-Summe und Optimieren der Exponenten
(vgl. [Howard et al., Lemma 1 und Theorem 1](https://arxiv.org/abs/1808.03204)).
Bei $\varepsilon=0$ ist das Signal fuer $D>Tv$ exakt null.
Dies ist eine Schranke fuer **diesen** Vertrag, keine
fundamentale Ausbreitungsgeschwindigkeit oder Lorentz-Symmetrie.
Sie ist unabhaengig vom Horizont, sofern dieselbe Driftschranke
gilt. Ein wechselnder Kernel aendert diese Aussage nicht,
solange nur der beschraenkte Drift des Kopfes wechselt und
die Writes und Altersgewichte unveraendert definiert sind.
Eine lokal gesteuerte Rueckantwort von B nach A wuerde
einen weiteren Besuch des einzigen Schreibers in A erfordern.

## Positivkontrolle: Ankunft ist messbar, aber keine Paarkraft

In den beiden vorbereiteten Zustandsfenstern unterscheidet
sich nur der juengste Punkt, also der Kopf. Der Altersnullterm
faellt bei einer radialen Kraft weg. Ist $L$ eine
Lipschitz-Schranke der Kraft und
$g=|\eta|L\sum_{j\ge1}w_j<1$, dann sind die Folgemittelwerte
$\mu_\pm=a_\pm+b(h_\pm)$ verschieden, denn

$$
|\mu_+-\mu_-|\ge(1-g)|a_+-a_-|.
$$

Das gilt insbesondere mit der bereits gesicherten L3-Schranke
$g\le5/48$ in einem synthetischen Fenster, nicht erst auf der
L3-Bahn. Bei positivem Rauschen unterscheidet ein B-Readout
mit Altersinformation die beiden Gesetze bereits beim
naechsten Update, falls B Inneres hat: Es erhaelt den neuen
Punkt, wenn dieser in B landet, und sonst das Symbol
`kein Write`. Die beiden isotropen Gaussdichten haben
verschiedene Mittelwerte und koennen nur auf einer Hyperebene
denselben Wert haben. Ihre Werte auf B und damit die
Verteilungen dieses markierten Ankunftssignals sind nicht
identisch. Bei grosser Distanz kann der Unterschied sehr
klein sein, im Einklang mit der Laufzeitgrenze.

**Der Gegencheck ist $\eta=0$:** Auch ohne jede Memory-Kraft
lassen sich die Einstellungen ueber den spaeteren Write in B
unterscheiden. Reine Ankunft, Ankunftszeit oder Positionsantwort
belegen damit keine Wechselwirkung zweier Objekte. Identische
alte B-Eintraege koennen den Kopf seinerseits beim Lesen
beeinflussen; das macht B nicht zu einem zweiten autonomen
Akteur.

## Warum die geglaettete Fernantwort nicht widerspricht

Ein am Ort $z\in B$ ausgewerteter **globaler** Kraft-Readout
aendert sich dagegen bereits mit dem Write in A, und zwar um

$$
-\eta w_0\left[\nabla K(z-a_+)-\nabla K(z-a_-)\right].
$$

Die ganze alte Spur hebt sich in der Differenz weg.
Bei einem nichttrivialen radialen Gauss-Kernel ist diese
Differenz im Allgemeinen nicht null. Entlang der Verbindungslinie
koennte sie nur dann ab einem festen Abstand identisch null sein,
wenn die analytische Kraftkomponente periodisch waere; ihr
Abklingen erzwingt dann, dass sie identisch null ist.
Der Wert ist im Ein-Schreiber-Modell berechenbar, aber kein
zweiter Zustand, der in B ohne Kopf vor Ort fortgeschrieben wird.
Ein autonom reagierender Detektor oder ein Feld, das diesen
Wert an B fortschreibt, muesste separat begruendet werden.

**Entscheidung:** Die vorhandene Regel hat in diesem Vertrag
einen nachweisbaren klassischen Transportkanal, aber keinen
zweiten unabhaengigen lokalen Lese-/Schreibprozess.
Fuer eine Paarbehauptung muss neben endlicher Formtreue eine
B-Antwort jenseits der transportierten Writes vorhersagbar
sein. Eine andere Auswertung derselben Rohspur kann diese
Anforderung nicht erfuellen; ein anderer aus der gemeinsamen
Dynamik abgeleiteter Traeger waere gesondert vorzulegen.
Eine Bell- oder Gravitationsdeutung folgt weder aus
der verzoegerten Ankunft noch aus dem sofort berechneten
Kernelwert. Die
[Ein-Schritt-Kontrollen](../../tests/test_fifo_local_subsystems.py)
trennen beide Messungen an vorgegebenen Fenstern und
benoetigen weder einen Zielorbit noch eine Parametersuche.
