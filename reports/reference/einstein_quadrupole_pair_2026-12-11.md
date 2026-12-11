# Ein gemeinsamer Schwerkraft- und Quantentest mit erhaltenen Quellen

Stand: 2026-12-11. Gesetzte linearisierte Quantengravitation als
Referenz; kein neues Memory-Modell, keine Zielsimulation.

Der [Einstein-Quelltest](einstein_common_source_benchmark_2026-12-07.md)
prueft den Tensorzaehler und Energiefluss; der
[skalare Paartest](retarded_scalar_two_probe_entanglement_2026-12-06.md)
prueft eine Phase und ihren Kontrast. Hier benutzen beide Pruefseiten
dieselbe Einstein-Kopplung. Der Paararm hat vollstaendig erhaltene
Testquellen, gleiche Gesamtmasse und gleichen Schwerpunkt je Zweig.
Der gemischte Energiebeitrag ist bei kollinearer Anordnung exakt
proportional zu $R^{-5}$. Er liefert bei geeigneter Haltezeit
Verschraenkung bei schwacher Kopplung an das lineare Vakuum.

## Zwei unabhaengig schaltbare Quadrupole

Einheiten $c=\hbar=1$. Die Mittelpunkte der Ballregionen A und B
liegen im Abstand $R$ auf der $z$-Achse. In jedem Ball sei $f_i$
ein glattes, radiales, kompakt getragenes Profil mit Integral eins.
Die Baelle beruehren sich nicht. Sei $b_i\in\{0,1\}$ das jeweilige
Zweiglabel, und setze $q_i(t,x)=b_i\lambda_i f_i(x)\chi_\tau(t)$.
Die glatte Zeitform $\chi_\tau$ hat zwei feste Schaltrampen und ein
Plateau der Laenge $\tau$. Vor und nach dem gesamten Fenster ist
$\chi_\tau=0$. Zum gemeinsamen statischen Hintergrund addiere nur

$$
\delta T_i^{00}=\partial_z^2 q_i,\qquad
\delta T_i^{0z}=\delta T_i^{z0}=-\partial_t\partial_z q_i,\qquad
\delta T_i^{zz}=\partial_t^2 q_i.
$$

Damit gilt $\partial_\mu\delta T_i^{\mu\nu}=0$ identisch. Raumintegral
und erstes Raummoment von $\delta T_i^{00}$ sowie Gesamtimpuls
verschwinden durch partielle Integration. Es wird Materie umverteilt,
nicht Masse zu- oder abgeschaltet. Eine glatte zweigunabhaengige
Ruhedichte kann alle lokalen Dichteaenderungen uebertreffen.
Das sind vorgegebene erhaltene Testspannungen, keine hergeleitete
Mechanik fuer die Praeparation. Zwei koharente Zweiglabels und das
Fehlen zusaetzlicher zurueckbleibender Zweigaufzeichnungen werden
vorausgesetzt. Zur Rolle der Schwerpunktbilanz und der Apparatur
siehe [Belenchia et al.](https://arxiv.org/abs/1807.07015) und
[Christodoulou et al., Appendix](https://arxiv.org/abs/2202.03368).

Die Kopplung $\tfrac12\int h_{\mu\nu}\delta T_i^{\mu\nu}$ ist nach
partieller Integration $-\int q_i R_{0z0z}^{(1)}$, mit der Konvention
$R_{0z0z}^{(1)}=\partial_t\partial_z h_{0z}
-\tfrac12(\partial_z^2 h_{00}+\partial_t^2 h_{zz})$.
Die Testvariable ist damit eine lokale linearisierte Gezeitenkomponente.
Gleichwertig ergibt Einsetzen der Testtensoren in den Einstein-Zaehler
den Faktor $(k_z^2-\omega^2)^2/2$ vor dem masselosen retardierten
Nenner $|k|^2-(\omega+i0)^2$. Im nichtlokalen Anteil darf der Zaehler
durch $(|k|^2-k_z^2)^2/2$ ersetzt werden: Die Differenz nach Division
ist ein Polynom, also ein Kontaktterm ohne A-B-Beitrag. Der verbleibende
Pol ist derselbe, der den Gezeitenoperator auf den beiden
transversalen Tensorpolarisationen traegt.

## Gemischte Phase: dieselbe Normierung wie fuer die Kraft

Auf dem Plateau ist nur die Umverteilung von $T^{00}$ aktiv.
Die gemischte Zweigenergie $E_\times=E_{11}+E_{00}-E_{10}-E_{01}$
enthaelt weder den gemeinsamen Hintergrund noch Einzelterme. Mit
der Newton-Normierung des Einstein-Quelltests folgt

$$
E_\times=-G\lambda_A\lambda_B\iint
 \frac{(\partial_z^2 f_A)(x)(\partial_z^2 f_B)(y)}{|x-y|}\,dx\,dy
=-G\lambda_A\lambda_B\,\partial_R^4\frac1R
=-\frac{24 G\lambda_A\lambda_B}{R^5}.
$$

Die mittlere Coulomb-Antwort der beiden radialen Profile ist
fuer disjunkte Ballregionen exakt $1/R$;
die Ableitungen folgen durch partielle Integration. $R^{-5}$ ist
also der **gemischte Quadrupolterm**, nicht das Fuehrungsverhalten
der gesamten Kraft. Die Raumableitung desselben Terms gibt
die gemischte Kraft auf dem Plateau.

In $3+1$ Dimensionen nimmt der retardierte masselose Kern fuer A-B
nur Laufzeiten bis zum maximalen Punktabstand der beiden Baelle
auf. Zwischen den Schaltraendern und ausserhalb deren Laufzeitfenstern
ist die Phasenrate daher $-E_\times$. Die gemischte Phase hat die
Form $-E_\times\tau+O(G|\lambda_A\lambda_B|)$ mit einer in $\tau$
beschraenkten Randkorrektur bei festen Profilen, Abstand und Rampen.
Sind die kompletten Quellenfenster raumartig getrennt, entfaellt
der gemischte Kommutator. Fuer diese diagonale Phasenkopplung sind
die verbleibenden Fluktuationen dann eine Mischung korrelierter
lokaler Phasen, keine Verschraenkungsquelle.

## Kontrast: genau dieselbe geschaltete Quelle

In der linearen Quantenreferenz verschiebt eine vorgegebene
erhaltene Quelle das Vakuum der abstrahlenden Moden kohaerent,
siehe [Skagerstam, Eriksson und Rekdal, Abschnitte IV--V](https://arxiv.org/abs/1806.07471).
Die beobachtbare Groesse nach Wiedervereinigung ist der Ueberlapp
der zu zwei Zweigen gehoerenden Abstrahlungszustaende. Die
transversale spurfreie Projektion liest auf der Massenschale nur
$\delta T^{zz}$; die Modenverschiebung enthaelt daher den Faktor
$\widehat{\chi_\tau''}(|k|)\widehat f_i(k)/\sqrt{|k|}$, bis auf
Normierung und beschraenkte Winkelprojektion. Im Vakuum ist das
Quadrat der Normdifferenz damit durch eine Konstante mal

$$
G(|\lambda_A|+|\lambda_B|)^2
 \int_0^\infty k\,|\widehat{\chi_\tau''}(k)|^2\,dk
$$

beschraenkt. Die zweite Ableitung besteht aus zwei glatten
festen Rampenprofilen, von denen eines nur zeitlich verschoben
wird. Das Integral bleibt daher gleichmaessig in $\tau$
beschraenkt. Auch die Phase des koharenten Ueberlapps ist von
dieser Ordnung. Bei $\lambda_i=\epsilon\lambda_i^{(0)}$ und
festen nichtverschwindenden $\lambda_i^{(0)}$ erreicht man eine
gemischte Phase von Betrag $\pi$ mit $\tau$ von Ordnung
$\epsilon^{-2}$, waehrend der Kontrastverlust wie
$O(\epsilon^2)$ verschwindet. Nach lokalen Phasenkorrekturen
naehert sich der Zustand aus $|+\rangle_A|+\rangle_B$ dem
verschraenkten Zustand eines kontrollierten Phasengatters.

**Reichweite des Benchmarks.** Ein nur ueber lokale
Messoperationen und klassische Nachrichten vermittelter Kanal
liefert diese Verschraenkung nicht aus einem Produktzustand.
Umgekehrt belegt das Ergebnis allein weder eine eindeutige
Quantisierung der Gravitation noch eine tensorielle Quelle;
ein separat eingesetzter kohaerenter Zweiteilchenoperator kann
die statische Phase nachbilden. Die Diskrimination verlangt
zusaetzlich die Energieflussarme des Einstein-Quelltests,
die retardierte Antwort und eine aus derselben Dynamik begruendete
Kontrastprognose. Der Nachweis hier gilt im linearen Referenzmodell
mit extern gehaltenen Quellen und beweist weder einen realen
Apparaturaufbau noch die Herleitung der Qubits oder der
Quellkopplung aus Knoten.
