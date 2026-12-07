# Zwei getrennte 3D-Referenztraeger bis zur Ankunft eines Signals

Stand: 2026-12-07. Analytischer Anschluss an die
[Formpruefung](shared_memory_rotating_carrier_stability_2026-12-06.md)
und den [retardierten Empfaenger](shared_memory_retarded_receiver_2026-12-06.md).
Kein neuer Modellterm, keine Simulation und keine FIFO-Ableitung.

**Ergebnis.** Zwei separat praeparierte Kerne bleiben bei grossem
Abstand in einem Zeitfenster proportional zum Abstand erkennbar.
In diesem Fenster liefert ein lokaler Speicherimpuls in A eine
kausale lineare Antwort im Kern von B, verschieden vom Vergleich
mit demselben Sender ohne B. B startet vor dem Eingriff exakt wie
der isolierte Traeger. Der Nachweis betrifft die Ankunft samt
lokaler Antwort, nicht die bleibende Paardynamik nach dem Puls.

## Getrennte Praeparation und Aussage

Fixiere dieselbe Frequenz $\omega$ in einem koerziven Intervall fuer
beide Kerne. Sie haben beliebig festgelegte relative Phase und Zentren
bei $\mp(d/2)e_1$. Sei $\bar U_d$ ihre Summe im mitrotierenden
Koordinatensystem, mit verschwindenden mitrotierenden Geschwindigkeiten.
Praepariere links den exakten Traeger A und rechts den exakten Traeger
B, verklebt durch einen glatten Cutoff in $|x_1|<d/8$.
Die Zeitdaten werden genauso verklebt. Damit stimmen alle Anfangsdaten
in festen Kernumgebungen mit den jeweiligen isolierten Traegern
ueberein, es ist nicht schon die Summe zweier Tails an jedem Punkt.

Fuer jedes feste $L>0$ und jedes feste ganzzahlige $s\ge3$ gibt es
$C,\mu>0$, so dass die glatte paarweise Praeparation fuer grosse $d$
auf $[0,Ld]$ im hohen Sobolev-Raum existiert und

$$
\sup_{0\le t\le Ld}\|U_d(t)-\bar U_d\|_{\mathcal E_s}
\le C e^{-\mu d}.
$$

$\mathcal E_s$ ist $H^{s+1}$ fuer $u$, $H^s$ fuer $u_t,m,m_t$,
jeweils fuer beide reelle Komponenten. $U_d$ und $\bar U_d$ sind
hier die Zustandsvektoren, einschliesslich Geschwindigkeiten.
Die Konstanten koennen von $L,s,\omega$ und dem Einzelprofil abhaengen.
Die Aussage gilt auch fuer eine zusaetzliche glatte Anfangsstoerung
der Groesse $O(e^{-\mu_0 d})$ in dieser Norm, mit passender
positiver Rate und festem $\mu_0>0$.

## Warum die Laufzeit nicht aus dem Fehlerbudget faellt

**Einzelkerne.** Sei $C_1$ die lineare Ladungsaenderung und
$J_j$ die linearen Impulsinvarianten. Die
[Phasen- und Lageprojektionen](shared_memory_receiver_phase_record_2026-12-06.md)
haben Ableitungen $C_1$ und $J_j$. Die lineare Energie kontrolliert
die Formanteile orthogonal zu Phase und Translation auch wenn
$C_1\ne0$: In der Energie ist der langsame Geschwindigkeitsanteil
$(C_1-2\omega\langle\psi,a\rangle)^2/\|\psi\|_2^2$. Nach
Abspaltung des Festladungs-Hessians bleibt nur ein linearer Term
in $\langle\psi,a\rangle$ und eine Konstante. Der lineare Term
wird durch Koerzivitaet und ein Vielfaches von $C_1^2$ kontrolliert.
Die Projektionen auf die Nullrichtungen koennen daher hoechstens
linear in der Zeit wachsen. Das gibt eine Schranke $C(1+t)$
fuer die volle lineare Evolution in der Energienorm. Raeumliches
Differenzieren kommutiert mit der Hauptwelle und der lokalen ODE;
die Kommutatoren der glatten Koeffizienten haben mindestens eine
Ableitung weniger. Duhamel und Induktion liefern daher
$C_s(1+t)^{p_s}$ in $\mathcal E_s$ fuer ein endliches $p_s$.
Der leere Vergleich hat einen positiven linearen Energieblock und
erfuellt dieselbe Art Schranke. Phase und Translation der
Einzelkerne aendern die Konstanten nicht.

**Zwei Zentren, feste Zeitbloecke.** Linearisiere im mitrotierenden
System um die feste Summe $\bar U_d$. Lokalisiere eine Loesung dieser
autonomen Linearisierung mit drei glatten Funktionen: zwei sind
eins in den Kernkugeln vom Radius $d/4$ und null ausserhalb $d/3$;
die dritte ergaenzt die Summe zu eins. In jeder Region gilt ihre
Einzelkern- bzw. Vakuum-Linearisation bis auf einen
Koeffizientenfehler $O(e^{-\mu_0 d})$, auch in den fuer
$\mathcal E_s$ benoetigten Ableitungen. Der Wellenkommutator
hat die Form $2\nabla\chi\cdot\nabla u+(\Delta\chi)u$ und ist
als Quelle in $H^s$ beschraenkt durch $C_s d^{-1}\|U\|_{\mathcal E_s}$.
Die Speicher-ODE hat keinen Raumkommutator.
Fuer jedes feste $T$ ergibt Duhamel nach Summation der drei
Teilnormen eine Abschaetzung

$$
\sup_{0\le t\le T}\|U(t)\|_{\mathcal E_s}
\le C_s'(1+T)^{p_s}\|U(0)\|_{\mathcal E_s}
+\epsilon_d C_{s,T}\sup_{0\le t\le T}\|U(t)\|_{\mathcal E_s},
\qquad \epsilon_d\longrightarrow0 .
$$

Hier bleibt $C_s'$ von $T$ und $d$ unabhaengig. Fuer grosses
$d$ absorbiert man den Fehler und kann den Block wegen
Autonomie wiederholen. Da
$T^{-1}\log[2C_s'(1+T)^{p_s}]\to0$, gilt fuer jede vorgegebene
Rate $\gamma>0$ und hinreichend grossen Abstand die
Propagatorschranke $C_\gamma e^{\gamma t}$. Damit ist nicht
behauptet, dass der Paaroperator stabil ist; nur eine
abstandsunabhaengige positive Mindestwachstumsrate entfaellt.

**Kontrolle der wirklichen Entwicklung.** Beim Einsetzen der
Summe in die nichtlineare Gleichung fehlen nur lokale
Mischprodukte der zwei exponentiellen Tails. Ihr Normfehler und
der Fehler der Verklebung sind $O(e^{-\mu_0 d})$ fuer eine
positive $\mu_0$; in jedem Raumhalbraum ist mindestens eines
der Profile mit seinen Ableitungen klein. Der Rest nach
Linearisierung ist $O(\|U-\bar U_d\|_{\mathcal E_s}^2)$
in der Quellen-Norm (Sobolev-Algebra). Waehle $\gamma L<\mu_0/2$.
Duhamel und ein Bootstrap auf
$\|U(t)-\bar U_d\|_{\mathcal E_s}\le K e^{-\mu_0 d}e^{\gamma t}$
schliessen: Nach Division durch $e^{\gamma t}$ sind Startfehler
und konstante Quelle durch $C_\gamma(1+1/\gamma)e^{-\mu_0 d}$
beschraenkt; der quadratische Beitrag ist hoechstens ein
Vielfaches von $K^2 e^{-2\mu_0 d}e^{\gamma t}/\gamma$.
Die lokale glatte
Wohldefiniertheit kann fortgesetzt werden, solange diese Norm
beschraenkt bleibt. Dies beweist die behauptete Zeitspanne, ohne
eine globale Theorie im kritischen Energieraum zu benoetigen.
Die Verwendung lokalisierter Einzelkerne ist aus
[Klein-Gordon-Multisolitonen](https://arxiv.org/abs/1210.7953)
vertraut; deren Satz zu asymptotischen bewegten Solitonen
wird hier nicht importiert.

## Kausaler Unterschied zum selben Sender allein

Waehle $L>1/c$. Die verklebte Zweikern-Bahn existiert also bis
hinter die Laufzeit $d/c$ und $u(t_*,x_B)\ne0$ an der Ankunft
$t_*=d/c$. Vergleiche mit dem exakten isolierten A-Traeger,
ohne B. Bei der Anfangspraeparation sind die Daten in A
identisch; ein Impuls nur in A's Speicher hat deshalb in beiden
Hintergruenden denselben Aussendefaktor $M_A e$. Dort kann er
mit einem glatten radialen Profil um A entlang seiner internen
Amplitude gesetzt werden. Die beiden Vorzeichen lassen B
anfangs vollstaendig gleich. Sie haben auch dieselbe Energie
und Ladung; der Zusatz zum Gesamtimpuls verschwindet wegen
der radialen Praeparation und ungeraden Profilableitung.

Nach dem retardierten Empfaengervergleich unterscheidet sich
der lokale kubische Vorderkantenkoeffizient in B um

$$
\frac{1}{24\pi c^2 d}
[M_B^{\rm Paar}-M_B^{\rm nur\,A}]^\top M_A e.
$$

Im Paar ist $M_B-gI=h(|u|^2 I+2uu^\top)$ in der B-Kernregion
strikt positiv; im Sender-allein-Vergleich ist sein Beitrag
exponentiell klein. Der Unterschied ist daher fuer grosses
$d$ nicht null. Die Punktformel beschreibt den Antwortkern.
Ein hinreichend eng geglaetteter lokaler Impuls und ein
lokaler Sensor erhalten den Kontrast durch Stetigkeit.
Vor Erreichen des Sensors sind beide A-Varianten lokal
identisch; nach der Ankunft unterscheiden sich ihre
gemessenen Speicherantworten vom Sender-allein-Vergleich.
Dies ist eine lineare Antwort um eine wirkliche, getrennt
praeparierte Zweikern-Bahn im angegebenen Fenster, nicht
bloss um eine addierte Momentaufnahme.
Fuer jedes so festgehaltene $d$ bleibt der Kontrast auch fuer
hinreichend kleine endliche Pulse ungleich null: Die glatte
Loesungsabbildung ist in $\mathcal E_s$ differenzierbar, und
das abgeglichene Signal zwischen den beiden Vorzeichen hat
die nichtverschwindende lineare Ableitung. Daraus folgt keine
abstandsunabhaengige untere Schranke fuer seine Messgroesse.

**Offen bleibt**, ob nach Abzug des auslaufenden Signals eine
bleibende relative Phase oder lokale Kernladung uebrig bleibt.
Die [Phasenspur am Einzeltraeger](shared_memory_receiver_phase_record_2026-12-06.md)
beweist das nicht fuer ein wechselwirkendes Paar. Auch
Bindung, Fernwirkung, eine native Memory-Herleitung und eine
Quanten- oder Gravitationsdeutung folgen daraus nicht.
