# Schwerpunkt-erhaltender FIFO-Write und ein exaktes Fuenfeck

Stand: 2026-11-29. Antwort auf den
[fehlenden Galilei-Test des Paarmodells](fifo_hexagon_pair_window_2026-11-29.md).
Eine neue konservative Einzelreferenz, keine Fortsetzung des alten
Paarlaufs, kein nativer Kandidatenlauf und kein Parameterscan.

**Ergebnis.** Eine andere reversible Kopierkarte kann
gleichzeitig den Schwerpunkt, den Kopfort und die exakte
Kopie am Schnitt erhalten. Bei gleichen Kopf- und
Traegermassen schliesst die Schwerpunktbilanz damit
jedes nichtstationaere, beschraenkte und treue Orts-FIFO
im Schwerpunktsystem aus. Mit ungleichen Massen gibt es
ein exaktes, Galilei-kovariantes Fuenfeck mit drei
Speicherplaetzen und autonomem Rotor. Es ist quer
instabil. Kopf- und Registermassen sind in diesem
Modell deklarierte mechanische Parameter, keine
abgeleiteten Teilchenmassen.

## 1. Der Traeger gleicht den Massenschwerpunkt aus

Mit $t=y_{H-1}$, Registermasse $\mu$ und
Traegermasse $m_b$ setze $r=\mu/m_b$. Behalte
$x'=x$, $y'_0=x+b-t$ und $y'_j=y_{j-1}$ bei.
Aendere **nur** die Traegerzeile zu

$$
b'=(1-r)b+2r t-rx .
$$

Der Write erhaelt das Massenmoment
$m_x x+\mu\sum_jy_j+m_b b$ auch abseits der
exakten Kopierbedingung. Falls $b=t$ gilt,
wird $x$ exakt gespeichert. Der Traeger
sammelt den alten Ort nicht mehr als seine
identische Position ein, sondern kodiert
ihn reversibel: Aus $e=y'_0-x=b-t$
folgt $t=(b'-(1-r)e+rx)/(1+r)$.
Ein frei beweglicher Traeger mit Masse
uebernimmt damit den mechanischen
Ausgleich, ohne die Historienzeilen am
Schnitt gemeinsam zu verschieben.

Die Ortsmatrix $C$ ist invertierbar.
Ihr Kotangentiallift $(C,C^{-T})$ erhaelt
den Gesamtimpuls wegen $C\mathbf1=\mathbf1$.
Weil ausserdem $C^T\mathcal M\mathbf1=\mathcal
M\mathbf1$ gilt, kommutiert er mit
$p\mapsto p+\mathcal M\mathbf1\,v$.
Ortsdifferenzen im Flug sind boost-invariant;
am Write heben sich die zusaetzlichen
kinetischen Terme auf, weil der Gesamtimpuls
auf beiden Seiten gleich ist. Daher bleibt
die Rotorzeit unter dem Boost gleich.
Das ist ein Test der Galilei-Kovarianz des
Referenzmechanismus, nicht relativistische
Kovarianz. Der diskrete kanonische Rahmen
ist methodisch mit
[Leok und Zhang](https://arxiv.org/abs/1001.1408)
vergleichbar; die konkrete Kopierkarte folgt aus
der Massenbilanz hier.

## 2. Die Massenbilanz erzwingt eine andere Schreibgeometrie

Setze $P=0$ und waehle den festen Schwerpunkt als
Ursprung. Fuer eine treue Historie am Schnitt
gilt $y_{j,n}=x_{n-1-j}$ und beim korrekten Write
$b_n=x_{n-H}$. Daher erfuellt jede Komponente
der Kopfposition die Rekursion zum Polynom

$$
p(z)=m_x z^H+\mu\sum_{j=0}^{H-1}z^j+m_b .
$$

Fuer eine Einheitskreis-Nullstelle $z\ne1$
fordert $(z-1)p(z)=0$ insbesondere

$$
|m_x(z-1)+\mu|=|m_b(z-1)-\mu|.
$$

Da $\Re(z-1)=-|z-1|^2/2$, ist dies
aequivalent zur notwendigen Bedingung
$m_x=m_b+\mu$. Der Wert $z=1$ ist
keine Nullstelle von $p$.
Bei $m_x=m_b$ und $\mu=m_x$ hat das
multiplizierte Polynom die Form
$z^{H+1}+z-2$. Es hat wegen der
Dreiecksungleichung keine Nullstelle bei
$|z|<1$. Fuer beliebiges $\mu>0$ bei
gleichen Koerpermassen kann keine Wurzel
den Einheitskreis passieren. Also liegen
alle Wurzeln von $p$ strikt ausserhalb, und
eine beschraenkte Vorwaertsfolge ist im
Schwerpunktsystem trivial. Dies ist kinematisch:
Andere Kraftprofile oder Flugzeiten umgehen
es nicht, solange dieselbe Treue und
Schwerpunktbedingung gelten.

Fuer $H=3$ und $m_x=m_b+\mu$ faktorisiert
$p(z)=m_x(z+1)(z^2-(m_b/m_x)z+1)$.
Mit $m_x=1$ und
$\beta=m_b=(\sqrt5-1)/2$, $\mu=1-\beta$,
ist $\lambda=e^{2\pi i/5}$ eine Nullstelle.
Das erlaubt ein regelmaessiges Fuenfeck an
den Schnitten. Der alte gleichmassige
Sechseck-Vergleich ist hier kein moeglicher
Ausgangspunkt.

## 3. Ein exakter autonomer Flug fuer die fuenf Writes

Verwende eine relative harmonische Bewegung
von $d=x-b$ mit Frequenz eins. Schreibe $c$
fuer den Schwerpunkt von Kopf und Traeger
mit Masse $m_x+m_b$, $X_{\rm cm}$ fuer den
Schwerpunkt aller Register und Koerper.
Das uebrige Potential ist quadratisch in
$c-X_{\rm cm},y_j-X_{\rm cm}$, mit ihren
jeweiligen Massen und einer gemeinsamen
Frequenz $2\pi/T$. Damit vollenden diese drei
internen Moden je Write einen ganzen Umlauf,
waehrend $X_{\rm cm}$ frei und stetig laeuft.

Zur genauen Konstruktion am Eingang setze
$x=X$, $y_j=\lambda^{-j-1}X$, $b=y_2$.
Der relative Abstand wird am Write um den
Faktor $a=1/\beta$ vergroessert.
Sei $w$ der neueste Registerimpuls **nach**
dem Write; die eingehenden Registerimpulse
sind dann $\lambda^{-j-1}w$. Die kanonische
Impulskarte und die verlangte Rotation geben
fuer den Paarimpuls $Q$ und die
Traegerimpulse

$$
Q=(1+\lambda)w,\quad P_b^+=\lambda w/2,
\quad P_b=w+(1-\beta)\lambda w/2 .
$$

Der Gesamtimpuls ist null. Mit der reduzierten
Masse $k=\beta/(1+\beta)$ ist der relative
Impuls vor dem Write $k_0w$ und danach $k_1w$,
mit

$$
k_1=k(\lambda+\lambda^2)-\lambda/2,\qquad
k_0=a k_1.
$$

Die letzte Identitaet benutzt
$1-\beta=\beta^2$ und $\lambda^2-\beta\lambda+1=0$.
Setze $\cos T=1/(1+a^2)$ und
$w=k(\lambda-a\cos T)d/(k_1\sin T)$.
Dann bildet der relative Oszillator
$(ad,k_1w)$ genau auf $(\lambda d,\lambda k_0w)$
ab. Die anderen internen Koordinaten
kehren zu ihren Orten und Impulsen direkt
nach dem Write zurueck. Weil der neue
Write den Gesamtschwerpunkt erhaelt
und die Registerorte an diesem Schnitt
schon der noetigen Historie entsprechen,
ist auch der Paarmittelpunkt richtig.

Der fliegende volle Zustand ist also
genau die um $\lambda$ gedrehte
Eingangslage. Flug und Rotation erhalten
die innere Energie, somit ist die
Schreibarbeit null. Der einmal gesetzte
Rotorimpuls $\pi_s=M_s L/T$ erzeugt
dieselbe Dauer ohne Reset. Nach fuenf
Writes ist die relative Bahn geschlossen.

## 4. Zeitmarkierte Auslese und verbleibende Instabilitaet

In einem bewegten System tragen die materiellen
Register heute die Koordinaten $y_j(t)$;
der zugehoerige physische Kopfpunkt lag bei
der alten Zeit $t_j$. Mit damaligem Schwerpunkt
liest man den gespeicherten Ort als

$$
\widehat x(t_j)=y_j(t)-X_{\rm cm}(t)+X_{\rm cm}(t_j).
$$

Unter $q'(s)=q(s)+v s+d_0$ erhaelt diese
Ausgabe genau $v t_j+d_0$, nicht $v t+d_0$.
Das Fuenfeck erhaelt so auch im gleichfoermig
bewegten Bezugssystem die frueheren
Kopforte. Die Zeitmarke und der damalige
Schwerpunkt sind in dieser Referenz eine
Auslesekonvention, keine eigenstaendigen
Hamiltonschen Speicherfreiheitsgrade.
Bei beschleunigtem Schwerpunkt genuegt
die heutige Geschwindigkeit zur
Rueckrechnung nicht.

Der lineare Querschritt bleibt trotz dieser
Reparatur instabil. Senkrecht zur planaren
Bahn ist die Ableitung der lokalen
Schreibarbeit null, also auch die lineare
Rotorzeit-Aenderung. Der Normalblock ist
der exakte relative Flug nach dem Write (der
reine Schwerpunktdrift ist separat).
Die [Intervallkontrolle](../../tests/test_fifo_galilean_pentagon.py)
bildet ihn direkt aus den Radikalen der
Massen und der relativen Phase und belegt

$$
\det(-1.25 I-J)>0,\qquad \det(-1.15 I-J)<0 .
$$

Damit liegt mindestens ein echter
wachsender Multiplikator zwischen
$-1.25$ und $-1.15$ pro Write. Fuenf
aufeinanderfolgende Writes mit
Boost, exakter Kopie und rekonstruierter
Historie bestaetigen die Existenz im
[Referenzcode](../../experiments/current/reference/fifo_galilean_pentagon.py),
nicht Stabilitaet oder stabile Paarbindung.
Ein naechster Ansatz muss die
Quer-Rueckkehr veraendern, ohne die
massengewichtete Kinematik wieder
aufzugeben.

Das [linear stabilisierte Fuenfeck](fifo_restored_pentagon_2026-11-29.md)
aendert nur eine inaktive Speichermode und die Rotortraegheit.
Die Schwerpunktkinematik und die Schreiborte bleiben gleich.
