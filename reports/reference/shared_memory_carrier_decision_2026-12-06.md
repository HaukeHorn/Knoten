# Gemeinsames lokales Memory: Was ein Minimalmodell leisten muesste

Stand: 2026-12-06. Analytische Entscheidungsvorlage zu
[Option B](../../docs/status/architecture_decision.md), keine Auswahl
eines neuen Grundmodells, keine Simulation.

Der [rotierende 3D-Vergleich](shared_memory_rotating_carrier_2026-12-06.md)
prueft den Ausweg ueber eine interne Erhaltungsgroesse: lineare
Speicherkopplung reicht dort nicht, nichtlineare Rueckwirkung kann ein
lokalisiertes Profil tragen. Die neue Kopplungsform ist Referenzinput.

**Vorschlag zur Entscheidung.** Der [native Paartest](../../docs/status/project_priorities.md)
bleibt geschlossen, bis eine weitere Traegerkoordinate aus der alten
Regel begruendet ist. Als getrennte Hypothese waere stattdessen ein
gemeinsamer, lokal weiterentwickelter Zustand pruefbar, aus dem beide
Traeger als Muster folgen. Man setzt dann weder zwei Schreiber noch
eine Kraft zwischen benannten Teilchen ein. Man setzt aber verteilte
Freiheitsgrade, Nachbarschaft und deren lokale Dynamik neu voraus.

## Ein konkreter Positiv- und Nullvergleich

Auf einer vorgegebenen Linie sei $u(x,t)$ ein reelles Feld und $m(x,t)$
ein lokaler Speicheroszillator ohne eigenen Raumgradienten. Der
Energieansatz ist klassisch, mit $a,b,c,\Omega>0$ und $g$ reell:

$$
E=\int \left[\tfrac12u_t^2+\tfrac12m_t^2+\tfrac12c^2u_x^2
+\tfrac12a u^2+\tfrac14bu^4+\tfrac12\Omega^2m^2-gum\right]dx.
$$

Fuer nichtverschwindende Vakuumwerte ist die konstante Vakuumenergie
abzuziehen. Die reziproken Gleichungen sind
$u_{tt}-c^2u_{xx}+au+bu^3=gm$ und $m_{tt}+\Omega^2m=gu$.
Durch Elimination von $m$ wird die $u$-Gleichung nichtmarkovsch,
mit dem lokalen Antwortkernel $g^2\sin(\Omega t)/\Omega$ fuer $t>0$
und dem homogen fortentwickelten Anfangszustand des Speichers.
Das volle System bleibt Markovsch; die Ableitung ist eine einfache
Oszillatorelimination im Sinn von [Zwanzig](https://doi.org/10.1007/BF01008729),
hier ohne thermisches Bad, Dissipation oder stochastischen Antrieb.
Der endliche Ausbreitungsbereich kommt vom vorausgesetzten lokalen
Wellenteil, nicht aus diesem Zeitkernel.

**Was die Rueckkopplung ermoeglicht.** Sei $\mu=g^2/\Omega^2-a>0$.
Durch quadratische Ergaenzung wird das Potential, nach Vakuumabzug,

$$
\tfrac12\Omega^2(m-gu/\Omega^2)^2+\tfrac b4(u^2-\mu/b)^2.
$$

Im statischen Fall folgt $m=gu/\Omega^2$. Auf der Linie verbindet
$u(x)=\sqrt{\mu/b}\tanh[\sqrt{\mu/(2c^2)}(x-X)]$ die beiden Vakuua.
Die Loesung minimiert die statische Energie zwischen diesen festen
Randwerten: Das Quadrat aus $c u_x$ und $\sqrt{b/2}(\mu/b-u^2)$
hinterlaesst nur einen von den Randwerten bestimmten Term. Ohne
Rueckkopplung, bei $g=0$ und unveraendertem $a>0$, gibt es nur ein
Vakuum und keinen solchen Uebergang. Das beweist einen lokalisierten
Uebergang, keine Entstehung aus uniformem Start.

**Getrennte Vorbereitung ist im Vergleich moeglich.** Setze links den
exakten Kink mit Zentrum $-L$ und rechts seinen Antikink mit Zentrum
$+L$ ein, verbunden glatt im Zwischenstreifen $[-s,s]$. Starte mit
ruhenden Feldern und $m=gu/\Omega^2$. Wegen des lokalen
Abhaengigkeitsbereichs (Wellengleichung fuer $u$, lokale ODE fuer $m$)
stimmen beide Kernumgebungen vom Radius $R$ bis
$t<(L-s-R)/c$ mit den jeweiligen isolierten Loesungen ueberein.
Eine Aenderung nahe A laesst Bs Anfangsdaten gleich. Das ist eine
endliche Praeparation ohne eingesetzte Paarenergie, aber noch kein
Traegernachweis **waehrend** der gemessenen Wechselwirkung.

**Was nicht am Zeitgedaechtnis liegt.** Setzt man $m$ sofort auf
$gu/\Omega^2$, bleibt dieselbe statische $\phi^4$-Theorie erhalten.
Sie besitzt ohne Zeitkernel ebenfalls wechselwirkende Kinks, siehe
[Manton und Merabet](https://arxiv.org/abs/hep-th/9605038). Ein
Kink und seine Anziehung reichen hier somit nicht als Memory-Evidenz.
Die strengere Sofortkontrolle haelt auch die langsame Traegheit
$1+g^2/\Omega^4$ fest. Im Vakuum unterscheiden sich dann die inversen
linearen Antworten bei Frequenz $\nu$, fern von $|\nu|=\Omega$, exakt um

$$
D_{\rm voll}-D_{\rm sofort}
=-\frac{g^2\nu^4}{\Omega^4(\Omega^2-\nu^2)} .
$$

Das folgt aus der Subtraktion von statischem und quadratischem Anteil
in $-g^2/(\Omega^2-\nu^2)$. Es ist ein nachpruefbarer Unterschied im
linearen Feld, noch kein Nachweis der Antwort eines zweiten Traegers.

## Entscheidungskriterien und Abbruch

- **Paartest vor Teilchendeutung.** Zwei getrennte Uebergaenge mit
  unveraendertem Anfangszustand bei B; nur in A wird ein festgelegter
  kleiner Eingriff vorgenommen. B muss als Traeger erkennbar bleiben,
  und sein eigenes Signal muss sich von der statisch und
  niederfrequent abgeglichenen Kontrolle unterscheiden. Ein durchlaufender
  Feldimpuls allein oder ein Signal erst bei Verschmelzung zaehlt nicht.
- **Kein stiller Transfer nach 3D.** Unter gemeinsamer Raumskalierung
  eines statischen lokalisierten Profils skalieren Gradienten- und
  Vakuumenergie wie $\lambda^{d-2}$ und $\lambda^d$. Bei $d=3$ erlaubt
  die positive Summe kein nichttriviales stationaeres Profil. Das ist
  die [Derrick-Grenze](https://doi.org/10.1063/1.1704233) fuer diese
  statische Energie, kein Ausschluss zeitabhaengiger oder anders
  aufgebauter Traeger. Ein 3D-Mechanismus muesste von Beginn an einen
  benannten Ausweg aus dieser Schranke haben.
- **Keine neue Prioritaet ohne Autorentscheidung.** Einen einzigen
  solchen klassischen Paartest koennte man als neue Hypothese
  vorbereiten. Falls kein Unterschied zur angepassten Sofortantwort
  oder kein tragfaehiger Weg zu lokalisierten 3D-Objekten formulierbar
  ist, die konkrete Architektur nicht weiter ausbauen. Kein Nachfit.

Auch ein positiver Test wuerde nur zeigen, dass eine gemeinsame
Memory-Dynamik effektive Traeger und eine unterscheidbare Wechselwirkung
tragen kann. Weder der verteilte Zustand noch die Geometrie, eine
Quanten-Messregel oder universelle Gravitation waeren damit hergeleitet.
