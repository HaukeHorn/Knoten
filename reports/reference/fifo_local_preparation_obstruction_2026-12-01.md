# Zwei Speicherorte sind nicht zwei verschiebbare Knoten

Stand: 2026-12-01. Analytischer Anschluss an die
[Ein-Schreiber-Grenze](fifo_single_writer_subsystems_2026-12-01.md).
Unveraenderte Punktablage, keine neue Paarkraft,
keine Zieltrajektorie.

**Ergebnis.** Zwei Orte koennen in einer FIFO-Spur
abwechselnd wirklich erneuert werden. Das reicht
nicht fuer zwei unabhaengig praepartierbare Objekte:
Eine exakt affine relative Verschiebung der Teilspuren
bei unveraendertem Schreibzeitplan scheitert an jeder
beschraenkten analytischen Kraft. Fuer einen harten
Uebergang im eingefrorenen L3-Modell fehlt zudem
mindestens $43/48$ der geforderten Verschiebungsantwort.

## Ein exakter Test getrennter Orts-Praeparation

Seien $x_n$ die Kopfpositionen samt Anfangshistorie.
Untersuche eine Familie

$$
x_n(s)=x_n+s u_n
$$

mit gleichen Altersgewichten, derselben
Update-Reihenfolge und ggf. denselben additiven
Innovationen in allen Armen. Ein einfaches
Zwei-Knoten-Bild haette $u_n=a$ in der einen und
$u_n=0$ in der anderen Teilspur. Zwischenwerte
fuer die Reise sind erlaubt, solange sie fuer
jeden Index affin in $s$ bleiben. Die Frage ist,
ob alle hinreichend kleinen Verschiebungen
exakte Bahnen derselben Regel geben.

Fuer jedes feste $n$ ist die rechte Seite der
Inkrementgleichung

$$
x_{n+1}(s)-x_n(s)
=\varepsilon\xi_n-\eta\sum_{j=0}^{H-1}w_j
\nabla K\!\left(x_n-x_{n-j}+s(u_n-u_{n-j})\right)
$$

eine reell analytische, auf ganz $\mathbb R$ in
$s$ beschraenkte Funktion, sofern die Kraft
$\nabla K$ diese beiden Eigenschaften besitzt.
Die linke Seite ist affin. Gilt die Gleichung
auf einem offenen Intervall, gilt die analytische
Identitaet fuer jedes reelle $s$. Daher muss
$u_{n+1}-u_n=0$ sein. Die Gleichung ist auch
ausserhalb des Intervalls definiert, selbst wenn
dort die Interpretation als getrennte Regionen
nicht mehr gilt.

Auf dem fortgeschriebenen Pfad bleibt nur
eine gemeinsame Translation als solche
affine Familie. Der Beweis betrifft
keine nichtaffine Deformation, keine
verschobenen Besuchszeiten und keine statistische
Entkopplung nach Grobkoernung. Auch ein
unbeschraenkter linearer Kraftvergleich ist
ausgenommen. Er kann etwa bei $H=2$ und
$\eta w_1\nabla K(r)=r$ genau $x_{n+1}=x_{n-1}$
liefern: zwei frei waehlbare Wechselorte,
aber noch keine Paarmechanik.

## Ein endlicher Fehlerwert fuer L3

Vergleiche zwei Update-Arme derselben Regel
und desselben Noise, mit Differenzen $e_n$.
Fuer eine $L$-Lipschitz-stetige Kraft folgt
ohne Linearisierung

$$
|e_{n+1}-e_n|
\le\eta L\sum_{j=0}^{H-1}w_j|e_n-e_{n-j}|.
$$

Bei einer reinen Verschiebung $a$ der alten
A-Punkte liegen alle alten Differenzen in
$\{0,a\}$. An einem direkt die Seite
wechselnden Write soll die Differenz von
$0$ auf $a$ oder zurueck springen. Ist
$G=\eta L\sum_jw_j<1$, betraegt der
Fehler am neuen Punkt mindestens
$(1-G)|a|$. Das gilt fuer Eintritt und Austritt,
fuer beliebige vorbereitete alte Punkte und
auch fuer endliche Verschiebungen.
Ein allmaehlicher Uebergang mit Differenzen
innerhalb des Segments $[0,a]$ erfordert
mindestens $\lceil 1/G\rceil$ Updates; das ist
nur eine notwendige Bedingung.

Fuer die [eingefrorenen L3-Parameter](../project/meta/preregistration/scalar_memory_loop_center_p2_protocol_2026-08-25.md)
ist $L\le1+3.5/9$. Denn der Operatornormbetrag
der Hesse-Matrix einer einzelnen isotropen
Gausskomponente mit Amplitude $A$ und Breite
$\sigma$ ist hoechstens $|A|/\sigma^2$.
Mit $\eta=0.075$ und $\sum_jw_j<1$ folgt
$G\le5/48$. Ein einzelner Write kann die
geforderte relative Verschiebung daher nicht
nachvollziehen; fuer den allmaehlichen
Segment-Uebergang sind mindestens zehn
Schritte noetig.
Die [Kontrollen](../../tests/test_fifo_local_subsystems.py)
verwenden den nativen Einzelschritt mit
synthetischen Fenstern und genau diesen
Parametern, nicht die Zielbahn.

## Echte Wechselorte als Gegenkontrolle

Bei einer exakten Zweipunktbahn mit Abstand
$r>0$ fallen gleichparige Altersbeitraege weg.
Schreibe $\nabla K(d)=\phi(|d|)d$ und
$W_{\rm odd}=\sum_{j\ {\rm ungerade}}w_j$.
Die notwendige und hinreichende skalare
Gleichung fuer den Wechsel ist
$1=\eta W_{\rm odd}\phi(r)$.
Bei L3 ist selbst die obere Schranke
$\eta W_{\rm odd}A_{\rm att}/\sigma_{\rm att}^2
\le7/240<1$; diese spezielle Bahn existiert
also nicht am eingefrorenen Punkt.

Ein ausserhalb von L3 fest gewaehlter
analytischer Vergleich zeigt dagegen echte
Wechselorte in derselben Regelfamilie:
$H=2$, $\alpha=1/2$, $\eta=6$ und
$K(d)=-\exp(-|d|^2/2)$ liefern
$r=\sqrt{2\log(3/2)}$.
Der native Code bestaetigt beide Writes und
die gemeinsame Translation. Die Verschiebung
nur eines Ortes zerstort den exakten Wechsel.
Existenz einer Zweipunktfolge ist also weder
unabhaengige Orts-Praeparation noch
Evidenz fuer zwei wechselwirkende Knoten.

## Konsequenz

Ein laengerer endlicher Speicher oder eine
weitere vorgegebene starre Geometrie behebt
das Hindernis nicht.
Ein strenger Ein-Kopf-Kandidat muesste zwei
langlebige, getrennt praeparierbare Moden
mit tatsaechlich mitreagierendem Uebergang
zeigen; zwei Ortsmaxima oder eine exakte
Wechselbahn genuegen nicht. Ein Ansatz mit
mehreren Schreibkoepfen ist eine andere
Modellentscheidung: etwa
[Le Meur (2026)](https://arxiv.org/abs/2609.10599)
setzt mehrere Teilchen und ihre Mittelwertkopplung
bereits an und beweist dann Resultate unter
zusaetzlichen Kontraktionsannahmen. Das ist
ein Vergleich fuer einen explizit geteilten
Kanal, keine Herleitung aus einem FIFO-Kopf.
