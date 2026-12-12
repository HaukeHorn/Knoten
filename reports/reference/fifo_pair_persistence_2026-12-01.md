# Zwei lokale FIFO-Spuren: Lebensdauer und Praeparation

Stand: 2026-12-01. Anschluss an die
[Praeparationsgrenze bei festem Schreibablauf](fifo_local_preparation_obstruction_2026-12-01.md).
Hier ist keine Wegform und keine Besuchsfolge vorgegeben. Ein Schreiber,
unveraenderte Punktablage, keine Zielsimulation.

## Ein Paar mit festem Mindestgewicht haelt nicht unbegrenzt

Ein operativer Kandidat soll zu jedem betrachteten Zeitpunkt zwei
Regionen mit Abstand mindestens $D>0$ und je gespeichertem
Rohgewicht mindestens $m>0$ besitzen. Die Regionen duerfen sich bewegen
oder aus der Spur geschaetzt werden. Glaettungsflanken gelten nicht als
weitere Writes. Die Schwellen $D,m$ bleiben fest.

Sei $0<q<1$, $w_j=M_0(1-q)q^j$ ohne Nachnormierung und
$H\in\mathbb N\cup\{\infty\}$. Die bedingte Verteilung des naechsten
Kopfs ist $N(x_n+b_n,\varepsilon^2I_d)$, mit $|b_n|\le B<\infty$ und
$\varepsilon>0$. Das gilt fuer die native beschraenkte Gausskraft
bei festem Gain, unabhaengig davon, welche Orte vorher besucht wurden.
Ein leerer Start aendert nur die Zahl der vorhandenen alten Eintraege.

Waehle $0<r<D/2$ und ein ganzes $k\ge 1$ mit

$$
R_H(k)=\sum_{k\le j<H}w_j<m.
$$

Fuer endliches $H$ genuegt $k=H$; fuer alle Horizonte zugleich
genuegt $M_0q^k<m$. Halten sich die naechsten $k$ Schreiborte im Ball
mit Radius $r$ um den **Kopf am Blockanfang**, liegt jeder Eintrag mit
Alter $j<k$ in diesem Ball. Der Ball trifft hoechstens eine der beiden
Regionen. In der anderen kann nur Restgewicht $R_H(k)$ oder weniger
liegen. Das gilt auch fuer eine nachtraegliche Wahl der Regionen.

Dieses Ereignis hat bedingt auf jede Vergangenheit Wahrscheinlichkeit
mindestens $p=\theta^k>0$. Solange der Kopf im gewaehlten Ball ist,
ist sein bedingter Mittelwert hoechstens $r+B$ vom Ballzentrum entfernt.
Jeder Punkt im Ball ist daher hoechstens $2r+B$ vom Mittelwert entfernt.
Integration der unteren Gaussdichte liefert den einheitlichen Wert

$$
\theta=\frac{\operatorname{Vol}_d(B(0,r))}{(2\pi\varepsilon^2)^{d/2}}
\exp\!\left(-\frac{(2r+B)^2}{2\varepsilon^2}\right).
$$

Die Blockereignisse muessen nicht unabhaengig sein. Bedingtes
Multiplizieren der Schranken fuer ihr Ausbleiben ergibt fuer die
erste Verletzungszeit $\tau$ eines messbaren Paar-Readouts

$$
\Pr(\tau>Nk)\le(1-p)^N,\qquad E[\tau]\le k/p .
$$

Startet der Ballblock nach einer endlichen Stoppzeit, gilt dieselbe
Schranke bedingt auf die bisherige Historie. Ein Block mit $k+\ell$ Writes
in demselben Ball erzwingt die Verletzung sogar an $\ell+1$
aufeinanderfolgenden Zeitpunkten. Damit loest weder ein mitreagierender
Reiseweg noch eine bessere Wahl der Regionen die **dauerhafte**
Zwei-Spuren-Aufgabe bei diesen Parameterskalen. Wiederbildung nach
einer Unterbrechung ist nicht ausgeschlossen. Die obere Schranke fuer
die mittlere Lebensdauer kann extrem gross sein und geht nicht
gleichmaessig durch $\varepsilon\downarrow0$ oder $q\uparrow1$.

## Ein spaeter Blick auf die Bahn liest die Praeparation nicht dauerhaft aus

Dieser zweite Test betrifft relative interne Praeparation, nicht
absolut verschobene Bahnen. Zwei unabhaengige, faire Startbits liefern
vier beliebige Praeparationsgesetze des relativen Zustands. Nach dem
Start gibt es keine weitere Bit-Eingabe und keine Seitendaten ueber
die Praeparation. Liest ein Detektor ab Zeitpunkt $n$ nur die spaetere
Inkrementfolge, dann gilt fuer jedes Entscheidungsverfahren

$$
\Pr(\text{beide Bits richtig})\le \tfrac14+\tfrac34\delta_n,
\qquad \delta_n=\min(1,C\rho^n),\quad \rho<1.
$$

Die [bestehende Mischkopplung](fading_memory_future_mixing_2026-11-21.md)
gibt die paarweise Totalvariationsschranke $\delta_n$ fuer die ganze
spaetere Inkrementfolge, uniform in den Startgeschichten; Mischen ueber
zufaellige Praeparationen erhaelt sie. Der [leere Start](../../paper/paper_i/research/transport_scope_2026-12-01.md#empty-start-is-not-a-burn-in-assumption)
hat dieselbe Art Kopplungsschranke. Waehle ein Referenzgesetz unter
den vier und vergleiche die vier disjunkten Entscheidungsereignisse
damit. Unter der Referenz summieren sich ihre Wahrscheinlichkeiten zu
eins; die drei anderen Terme koennen jeweils hoechstens $\delta_n$
groesser sein. Zufall im Detektor aendert das Argument nicht. Es
werden alle Versuche gewertet, nicht nur erkannte Paare.

Positionsdaten relativ zum Kopf **am Messbeginn** sind aus den
spaeteren Inkrementen rekonstruierbar. Ein festes, endliches juengstes
Spurfenster zur Messzeit ist ebenfalls erfasst, wenn man den
Beobachtungsbeginn um diese Fensterlaenge nach vorne zieht.
Ausgenommen sind die absolute Ankerposition, Aufzeichnungen vor
diesem Fenster, ein explizit mitgefuehrtes zusaetzliches Feld und
direkter Zugriff auf die gesamte unendliche Historie. Deren
unveraendert verschobener alter Rest ist nicht das spaetere
Bewegungssignal.

## Entscheidung

Bei festem positivem Rauschen und Vergessen ist ein **dauerhaftes**
Paar mit diesem lokalen Traeger und dauerhaft lesbarer unabhaengiger
Praeparation kein Ziel fuer eine Parametersuche mit derselben Regel.
Das sagt nichts gegen eine endliche, quantitativ nachgewiesene
Paarantwort. Wenn der Ein-Schreiber-Weg weiter untersucht wird, muss
er eine konkrete endliche Lebensdauer vorhersagen, in der eine
A-Praeparation bei unveraendertem B-Startsignal die spaetere B-Antwort
ueber die reine Schreibexklusivitaet hinaus veraendert. Alternativ
waere ein ausdruecklich spezifizierter singulaerer Grenzfall zu
begruenden. Ein Feld oder mehrere Schreiber sind andere Annahmen,
die diese Rechnung weder auswaehlt noch validiert.

Der Vergleich mit [Comets, Fernandez und Ferrari, Corollary 4.12](https://arxiv.org/abs/math/0009204)
ordnet den zweiten Test als Anwendung bekannter Verlust-von-Memory-
Methoden ein, nicht als neues allgemeines Mischtheorem.
[Le Meur, Gleichung (1)](https://arxiv.org/abs/2609.10599)
setzt mehrere Traeger und deren Kopplung von Anfang an an.
Das ist kein Gegenbeispiel zur Ein-Schreiber-Aussage.
