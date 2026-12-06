# Ladungs- und Impulsfluss zweier rotierender Memory-Traeger

Stand: 2026-12-06. Analytischer Paartest im
[klassischen 3D-Referenzmodell](shared_memory_rotating_carrier_2026-12-06.md).
Kein nativer FIFO-Claim, keine gesetzte Paarenergie und keine Simulation.

**Ergebnis.** Zwei entfernte Profile bleiben in einem kurzen festen
Zeitfenster an ihren Kernen unterscheidbar. Der Ladungsfluss durch die
Mittelebene ist fuehrend proportional zum Sinus ihrer relativen Phase;
der Impulsfluss ist proportional zum Kosinus. Das beides folgt aus der
gemeinsamen lokalen Feldgleichung. Die Praeparation ueberlagert schon
zu Beginn beide Tails. Sie besteht daher nicht den strengeren Test eines
Eingriffs in A bei vollstaendig unveraenderten Anfangsdaten in B.

## Gleiche Traeger, getrennt gesetzte Phasen

Fixiere ein Profil $(f,p)$ mit Frequenz $\omega$ in einem
[energetisch koerziven Intervall](shared_memory_rotating_carrier_stability_2026-12-06.md).
Fuer den folgenden Kurzzeitbefund wird keine globale orbitale
Stabilitaet vorausgesetzt. Platziere die Zentren bei $\mp L e_1$,
Abstand $d=2L$. Schreibe $f_A,f_B$ und $p_A,p_B$ fuer die
verschobenen Profile. Die Einheitsvektoren der internen Phasen seien
$e_A,e_B$, mit $e_A\wedge e_B=\sin\theta$.
Die Anfangsdaten sind

$$
u=f_Ae_A+f_Be_B,\qquad m=p_Ae_A+p_Be_B,\qquad
(u_t,m_t)=\omega(Ju,Jm).
$$

Das ist eine Addition von Praeparationen, keine exakte stationaere
Paarloesung. Es gilt $f(r)\sim K_f e^{-\kappa r}/r$,
$f'(r)\sim-\kappa f(r)$ und $p=g f/(\Omega^2-\omega^2)+O(f^3)$,
mit $\kappa=\sqrt{A_{\omega^2}}/c$.

## Zwei verschiedene Bilanzgroessen

Die Ladungsdichte $q=u\wedge u_t+m\wedge m_t$ erfuellt
$\partial_t q=c^2\nabla\cdot(u\wedge\nabla u)$. Die axiale
Impulsdichte ist $-u_t\cdot\partial_1 u-m_t\cdot\partial_1 m$.
Ihr Fluss durch die Ebene ist der Stress

$$
T_{11}=\frac{c^2}{2}\big(|\partial_1 u|^2-|\nabla_\perp u|^2\big)
 +\frac12(|u_t|^2+|m_t|^2)-V(u,m).
$$

Hier bezeichnet $V$ das lokale Potential ohne Gradient aus dem
Referenzmodell. $Q_B$ und $P_{B,1}$ sind die Integrale der jeweiligen
Dichte ueber den rechten Halbraum $x_1>0$. Die nach aussen
weisende Normale ist $-e_1$; daher gilt
$\dot Q_B=-c^2\int_{x_1=0}u\wedge\partial_1u$ und
$\dot P_{B,1}=\int_{x_1=0}T_{11}$.

Auf der Mittelebene ist $r=\sqrt{L^2+|x_\perp|^2}$ fuer beide
Profile gleich. $\partial_1 f_A=(L/r)f'(r)$ und
$\partial_1 f_B=-(L/r)f'(r)$. Mit
$d^2x_\perp=2\pi r\,dr$ liefert dies **exakt am Start**

$$
\dot Q_B(0)=-2\pi c^2 L f(L)^2\sin\theta .
$$

Im Stress koennen die beiden Einzelbeitraege abgezogen werden,
weil jeder separat einen zeitkonstanten Impuls in der Halbebene hat.
Der verbleibende quadratische Term ist
$-\cos\theta\, [c^2 f'(r)^2+A_{\omega^2} f(r)^2]$; der Fehler
ist $O(f(r)^4)$. Der Koeffizient $A_{\omega^2}$ enthaelt
den linearen Speicheranteil $-g^2/(\Omega^2-\omega^2)$
aus $V-\omega^2(|u|^2+|m|^2)/2$. Integration gibt mit

$$
\mathcal F(d)=4\pi c^2 K_f^2\,e^{-\kappa d}/d
$$

die asymptotischen Raten
$\dot Q_B(0)=-\mathcal F(d)\sin\theta+o(\mathcal F(d))$ und
$\dot P_{B,1}(0)=-\kappa\mathcal F(d)\cos\theta+o(\mathcal F(d))$.
Gleiche Vorzeichen der isolierten Ladungen erzwingen also keine
Abstossung. Bei $\theta=0$ zeigt der rechte Impulsfluss nach links,
bei $\theta=\pi$ nach rechts; bei $\theta=\pi/2$ verschwindet nur
der fuehrende Impulsterm, nicht der Ladungsfluss. Die
Kosinusabhaengigkeit ist aus Q-Ball-Vergleichen bekannt, etwa bei
[Bowcock, Foster und Sutcliffe, Abschnitt 4](https://arxiv.org/abs/0809.3895v2).
Der Nachweis hier benutzt die eigene 3D-Feld- und Speicherbilanz,
nicht eine uebernommene Teilchenkraft.

Auch in einer festen Kernkugel $\mathcal B$ um B mit Radius $a>0$
gibt es bereits am Start einen Ladungskontrast: Ihr Fluss ist
$c^2\sin\theta\,[f'(a)\int_{\partial\mathcal B} f_A -
f(a)\int_{\mathcal B}\Delta f_A]$. Fuer grossen Abstand liegt
die ganze Kugel im Tail von A, wo $\Delta f_A>0$ aus der
Profilgleichung folgt. Zusammen mit $f'(a)<0$ ist der Ausdruck
bei $\sin\theta\ne0$ strikt von null verschieden. Das ist eine
lokalere Messung als der Ebenenfluss; auch sie startet mit Ueberlappung.

## Warum das nicht nur eine Ableitung bei Zeit null ist

Die glatten, verschobenen Feldprofile haben gleichmaessig beschraenkte
hohe Sobolev-Normen. Fuer die semilineare Welle mit lokaler
Speicher-ODE liefert die Kurzzeitexistenz daher ein gemeinsames
$[0,T]$, unabhaengig von grossem $d$. Anders als in der
energiekritischen Norm ist die Nichtlinearitaet in hoher
Sobolev-Regularitaet lokal Lipschitz. Sie beginnt kubisch; der
lineare gekoppelte Welle-ODE-Teil hat Ausbreitungsbereich $ct$.

An einem Punkt der Mittelebene schneide die Anfangsdaten auf einer
festen Kugel ab, die seinen gesamten Anfangskegel fuer $[0,T]$
enthaelt. Die abgeschnittene Summe und beide abgeschnittenen
Einzelprofile haben dort hohe Sobolev-Normen $O_T(f(r))$,
gleichmaessig in Ebenenpunkt und $L$. Das folgt aus ihren
exponentiellen Tails samt Ableitungen und der festen Cutoff-Groesse.
Die drei exakten glatten Entwicklungen bleiben im Fenster
$O_T(f(r))$. Die Differenz zwischen der Entwicklung der Summe
und der Summe der Entwicklungen hat Nullstart, und ihre
Duhamel-Quelle ist $O_T(f(r)^3)$: Der lineare Teil hebt sich
auf, und jeder verbleibende Term hat mindestens Grad drei.
Sobolev-Einbettung kontrolliert damit am Ebenenpunkt die Felder
und ersten Ableitungen mit Fehler $O_T(f(r)^3)$ gegenueber der
gemeinsam rotierenden Superposition. Der Cutoff aendert wegen
endlicher Ausbreitung keinen dieser Werte.

In den quadratischen Flusstermen ergibt das $O_T(f(r)^4)$.
Die Ebenenintegration ist $O_T(e^{-4\kappa L}/L^3)$ und damit
$o(\mathcal F(d))$. Die beiden Anfangsformeln fuer die fuehrenden
Raten gelten somit gleichmaessig auf $[0,T]$. Fuer eine feste
Kernkugel zeigt derselbe Kegelvergleich mit der dortigen isolierten
Loesung eine Abweichung $O_T(e^{-\kappa d}/d)$ in lokalen Feldern
und ersten Ableitungen. Das sichert ein kurzes Beobachtungsfenster
mit zwei wiedererkennbaren Kernen. Es kontrolliert nicht die
Entwicklung ueber die viel laengere Zeit eines Austauschs von
Ladung der Ordnung eins. Ein Halbebenenfluss kann zudem Ladung
in Wellen statt in den Kern von B transportieren.

## Strengerer Test bei unveraendertem B

Beim Vergleich von $+\theta$ und $-\theta$ sind die punktweisen
Anfangsdichten von Energie und Ladung gleich, aber nicht der
volle Zustand oder der Anfangsimpuls. Eine bessere Kontrolle
waere, mit einer gleichphasigen Basis zu starten und *alle*
Feld- und Geschwindigkeitskomponenten nur nahe A mit
$e^{\pm J\chi(x)}$ zu drehen. $\chi$ sei glatt und ausserhalb
der A-Umgebung null. Beide Eingriffe haben dieselbe anfaengliche
Energie- und Ladungsdichte: Der zusaetzliche Gradiententerm
ist proportional zu $|\nabla\chi|^2$, da das Basisfeld reell
ausgerichtet ist. B hat diesmal identische Cauchy-Daten und darf
sich vor Erreichen seines Kausalbereichs nicht unterscheiden.
Eine danach nachweisbare A-auf-B-Antwort seines *Kerns* ist noch
nicht gezeigt. Der vorliegende Vergleich liefert weder Coulomb-
noch Gravitationsreichweite, keine Quantenregel und keine
Herleitung der gemeinsamen Felder aus dem FIFO.

Der [retardierte Empfaengervergleich](shared_memory_retarded_receiver_2026-12-06.md)
prueft den ersten kausalen Anteil bei identischen Anfangsdaten in B
und trennt ihn von einem abgeglichenen Wellendurchgang. Eine bis
zur Ankunft kontrollierte Zweikern-Entwicklung bleibt offen.
