# Lokale Vorhersage im Ein-Schreiber-FIFO braucht fast die ganze Historie

Stand: 2026-12-07. Analytischer Anschluss an die
[Ein-Schreiber-Grenze](fifo_single_writer_subsystems_2026-12-01.md) und die
[Grenze der lokalen Feldauswertung](fifo_field_local_closure_2026-12-01.md).
Unveraenderte Regel, kein neuer Paartest.

**Ergebnis.** Die exakte Verteilung der lokalen Writes in den
naechsten $H$ Schritten unterscheidet alle alten FIFO-Positionen
ausser dem aeltesten Slot, selbst in einem beliebig kleinen offenen
Gebiet $B$. Vom aeltesten Slot ist genau sein Kraftbeitrag beim
ersten Update vorhersagerelevant. Koennen alte Positionen ausserhalb
von $B$ variiert werden, reicht die lokale Rohspur nicht zur exakten
Vorhersage fuer beliebige Anfangshistorien.

## Beobachtung und Voraussetzungen

Seien $H\ge 2$, alle Altersgewichte $w_j>0$, der Gain $\eta\ne0$
und die unabhaengigen Positionsinnovationen isotrop Gauss-verteilt mit
fester Standardabweichung $\sigma>0$ pro Koordinate. Sei $K$ ein
nichtkonstanter reell analytischer Kernel mit $\nabla K(r)\to0$ fuer
$|r|\to\infty$, etwa der native Doppelkernel. Fuer die deterministisch
praeparierte Historie $z=(x_0,x_{-1},\ldots,x_{1-H})$ ist der erste
bedingte Mittelwert

$$
m_0(z)=x_0-\eta\sum_{j=0}^{H-1}w_j\nabla K(x_0-x_{-j}).
$$

Das lokale Protokoll an Schritt $i\ge1$ meldet die volle Position $x_i$,
falls $x_i\in B$, und sonst ein festes Symbol fuer keinen Write in $B$.
Die Verteilung umfasst auch die Folgen **ohne** Besuch; es wird nicht
nach einer Ankunft normiert. Vergleiche zwei Anfangshistorien:

1. Die Verteilungen der lokalen Protokolle an den Schritten $1,\ldots,H$ stimmen ueberein.
2. Die Positionen $x_0,x_{-1},\ldots,x_{2-H}$ und der erste Mittelwert $m_0$ stimmen ueberein.
3. Die Verteilungen der gesamten kuenftigen Kopftrajektorien stimmen ueberein.

Diese drei Bedingungen sind aequivalent.

## Beweis

Auf $B^k$ hat das Protokoll bis zum Schritt $k$ eine strikt positive
stetige Teildichte $f_k$: In diesem Fall sind die ersten $k$
Kopfpositionen beobachtet, und die Teildichte ist das Produkt der
entsprechenden Gauss-Uebergaenge. Fuer jeden solchen Praefix ist
$f_{k+1}/f_k$ als Funktion der naechsten Position auf $B$ die
Gaussdichte mit dem bedingten Mittelwert $m_k$ und bekannter Varianz
$\sigma^2$. Bei gleichem Protokollgesetz sind die Teildichten gleich
(fast ueberall und dann ueberall durch Stetigkeit). Zwei Gaussdichten
gleicher Kovarianz, die auf einem offenen Gebiet uebereinstimmen,
haben denselben Mittelwert: Der Logarithmus ihres Quotienten ist
affin in der Position. Daher sind $m_0$ und $m_k$ fuer alle Praefixe
in $B^k$ und $1\le k<H$ gleich.

Nach $H-1$ gemeinsamen hypothetischen Writes ist $x_0$ der einzige
urspruengliche Slot im Fenster, und zwar mit Gewicht $w_{H-1}$.
Gleichheit von $m_{H-1}$ liefert
$\nabla K(y-x_0)=\nabla K(y-\widetilde x_0)$ fuer alle $y\in B$.
Die Identitaet setzt sich analytisch auf den ganzen Raum fort.
Verschiedene Positionen wuerden eine nichtverschwindende Periode
des Gradienten ergeben. Das widerspricht seinem Abklingen und der
Nichtkonstanz des Kernels. Also ist $x_0=\widetilde x_0$.
Gehe danach rueckwaerts durch $k=H-2,\ldots,1$: Jeweils kommt im
aeltesten Slot genau eine weitere urspruengliche Position hinzu.
Bekannte Beitraege heben sich weg; dasselbe Argument bestimmt
nacheinander $x_{-1},\ldots,x_{2-H}$. Das beweist $1\Rightarrow2$.

Bei 2 kann man denselben ersten Gaussvektor verwenden. Der naechste
Kopf ist dann identisch und der einzige moeglicherweise verschiedene
alte Slot faellt beim Write heraus. Danach sind die ganzen Zustaende
gleich, also gilt 3. Und 3 impliziert 1 direkt.

Der Ausschluss des aeltesten Orts ist echt: In einer Dimension,
fuer $K(r)=\exp(-r^2/2)$ und Kopf bei null, liefern die aeltesten
Positionen $r$ und $2r$ mit $r=\sqrt{2\log(2)/3}$ denselben
Kraftbeitrag. Alle kuenftigen Writes haben dann dasselbe Gesetz.

## Konsequenz fuer die Paarfrage

Das obige Paar von Informationen genuegt zur exakten Vorhersage,
ist aber kein lokaler Zustand: Auch ausserhalb von $B$ liegende
Positionen sind im Allgemeinen unverzichtbar. Wenn die Hesse-Matrix
des Kernels bei einer moeglichen aeltesten Verschiebung invertierbar
ist, bestimmt $m_0$ in deren Umgebung zusaetzlich den aeltesten
Ort. Dort ist jeder stetige, exakt vorhersageerhaltende Code auf
einer offenen Menge von Vollhistorien injektiv. Nach der Invarianz
des Gebiets braucht eine Darstellung in $\mathbb R^m$ damit
$m\ge dH$: Fuer $m<dH$ koennte man sie mit Nullen auffuellen, und
das Bild waere zugleich offen und in einer echten Hyperebene.
Eine exakte Verdichtung des gesamten lokalen Write-Gesetzes
fuer beliebige Historien liefert also keinen kleineren
eigenstaendigen B-Zustand.

Das ist **kein** No-go fuer zwei wechselwirkende kollektive
Variablen auf einer eingeschraenkten Zustandsmenge, fuer
approximative Grobkoernung oder fuer rauschfreie Dynamik.
Die benutzten Besuchsfolgen koennen extrem selten sein:
Exakte Unterscheidbarkeit ist keine robuste Messbarkeit und
kein Nachweis fuer einen zweiten physikalischen Kanal. Eine
Wiederoeffnung des nativen Paartests braucht weiterhin eine
konkret abgeleitete und getrennt praeparierbare B-Variable mit
eigener Antwort jenseits der Besuche des einen Kopfes.
