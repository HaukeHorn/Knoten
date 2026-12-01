# Langsames Vergessen im offenen Raum

Stand: 2026-12-01. Gegenpruefung zum
[gemittelten Abschluss auf fester periodischer Box](fifo_slow_memory_averaging_2026-12-01.md).
Unveraenderte Gausskraft, ein Schreiber, keine Zieltrajektorie.
Die Ergebnisse betreffen den **eingefrorenen** Kopf fuer den
Boxabschluss und getrennt den **selbstkonsistenten** Kopf auf
der Zeitskala des Vergessens.

## Ein eingefrorener endlicher Speicher bindet den Kopf nicht

Sei $d\ge3$, $\varepsilon>0$ fest und $\nu$ eine beliebige
endliche, nichtnegative Spur in $\mathbb R^d$, ohne
Momentannahme. Die eingefrorene Regel ist

$$
X_{n+1}=X_n+b_\nu(X_n)+\varepsilon\xi_{n+1},
\qquad b_\nu=-\eta\nabla K*\nu .
$$

Eine endliche Gaussmischung hat $\nabla K\in L^2\cap L^\infty$.
Die jeweiligen Normen von $b_\nu$ werden durch
$|\eta|\nu(\mathbb R^d)$ mal der Kernelnorm beschraenkt.
Bei jeder festen Kopplung gilt $|X_n|\to\infty$ fast sicher.
Insbesondere gibt es keine stationaere Besuchswahrscheinlichkeit
$\pi_\nu$ in absoluten Ortskoordinaten.

**Beweis.** Schreibe $P_0^N$ fuer die ersten $N$ Schritte des freien
Gaussgangs $S_n$ ab demselben Ort $x$ und $P_\nu^N$ fuer den
eingefrorenen Kopf. Die [Entropie-Kettenregel](https://doi.org/10.1002/047174882X.ch2),
angewandt in dieser Richtung, gibt genau

$$
D(P_0^N\|P_\nu^N)
=\frac1{2\varepsilon^2}\sum_{n=0}^{N-1} E_{0,x}|b_\nu(S_n)|^2
\le
\frac{\|b_\nu\|_\infty^2+
\|b_\nu\|_2^2\sum_{n\ge1}(2\pi\varepsilon^2 n)^{-d/2}}
 {2\varepsilon^2}=C<\infty .
$$

Der Dichte-Maximalwert des freien Gangs liefert die Schranke
fuer $n\ge1$, uniform in $x$. Fuer jeden Ball $B$ ist die unter
dem freien Gang ab Zeit $M$ verbleibende erwartete Besuchszahl
von Ordnung des Restes von $\sum_n n^{-d/2}$.
Somit hat das Ereignis $E_{M,N}$, zwischen $M$ und $N$ B nie
zu besuchen, unter $P_0^N$ Wahrscheinlichkeit $p\to1$,
gleichmaessig in $N\ge M$. Anwendung der Datenverarbeitung
auf dieses Ereignis gibt fuer seine Wahrscheinlichkeit $u$
unter $P_\nu^N$ die Schranke $C\ge p\log(1/u)-\log 2$.
Erst $N\to\infty$, dann $M\to\infty$ liefert eine untere
Schranke $e^{-C}/2$ fuer das Ereignis, B nur endlich oft
zu besuchen, aus jedem Startzustand. Das Weglassen eines
endlichen Pfadpraefixes aendert dieses Ereignis nicht. Nach der
Markov-Eigenschaft ist seine bedingte Wahrscheinlichkeit
zu jedem endlichen Zeitpunkt mindestens $e^{-C}/2$.
Sie konvergiert fast sicher gegen seinen Indikator, der also
eins sein muss. Das gilt fuer abzaehlbar viele wachsende Baelle.
Ein stationaeres Wahrscheinlichkeitsmass muesste folglich in
jedem dieser Baelle Masse null haben, ein Widerspruch.

Damit ist der Boxabschluss mit einer eingefrorenen
stationaeren Kopfverteilung im offenen 3D-Raum nicht
verfuegbar. Das ist keine Aussage ueber die stationaere
**relative** Historie eines mitbewegten und schreibenden Kopfes
oder ueber endliche Einschlusszeiten.

## Selbstkonsistente Spur: freier Kopf auf der Vergessensskala

Setze jetzt die native Ablage wieder ein, mit leerem Start
(kein Punkt $X_0$ im Speicher), festem Gain $\eta$,
festen $M_0,\varepsilon>0$
und Altersgewichten $w_k=M_0\alpha(1-\alpha)^k$ ohne
Nachnormierung. Sei $P_{\alpha,H}^N$ das **volle Orts-Pfadgesetz**
bis Update $N$. Fuer $d\ge3$ gilt mit C unabhaengig von
$N,\alpha,H$, auch bei $H=\infty$,

$$
\|P_{\alpha,H}^N-P_0^N\|_{\rm TV}\le C\alpha\sqrt N .
$$

Fuer $d=2$ traegt die rechte Seite zusaetzlich den Faktor
$1+\log(N+1)$. In beiden Faellen geht der Abstand auf der
nativen Vergessensskala $N=O(1/\alpha)$ gegen null. In $d\ge3$
genuegt sogar $N=o(\alpha^{-2})$ fuer diesen Vergleich.
Das ist kein numerischer Befund und kein Grenzwert bei
mit $\alpha$ nachgeregeltem Gain oder Rauschen.

**Beweis.** Mit $F=|\nabla K|$ gilt fuer den freien Gang
uniform im Startort

$$
E_xF(S_k)\le a_k
=\min\!\left(\|F\|_\infty,
             \frac{\|F\|_1}{(2\pi\varepsilon^2 k)^{d/2}}\right).
$$

Setze $A_N=\sum_{k=1}^N a_k$. Das Quadrat der lokalen
Besuchssumme hat Erwartungswert hoechstens
$\|F\|_\infty A_N+2 A_N^2$: Fuer die Diagonale gilt
$F^2\le\|F\|_\infty F$; fuer $j>k$ konditioniere bei
$S_k$ und benutze $a_{j-k}$. Am Zeitpunkt $n$ ist die Folge
der freien Rueckwaertsdifferenzen $S_n-S_{n-k}$ in $k$
selbst ein freier Gang ab null. Der Beitrag bei Alter null
ist kraftlos. Weil alle anderen nativen Gewichte hoechstens
$M_0\alpha$ sind, folgt entlang des freien Referenzpfades

$$
E_0|b_{\alpha,H,n}|^2
\le (\eta M_0\alpha)^2
   (\|F\|_\infty A_N+2 A_N^2).
$$

Die Entropie-Kettenregel gilt weiter fuer die
pfadabhaengigen bedingten Gaussmittelwerte; sie summiert diese
Schranke durch $2\varepsilon^2$ geteilt. Die
[Pinsker-Ungleichung](https://arxiv.org/abs/cs/0603097)
gibt die behauptete Totalvariation, mit $A_N=O(1)$ in
$d\ge3$ und $O(1+\log N)$ in $d=2$. Dass der echte Kopf
seine eigene Spur liest, wird dabei nicht ignoriert: Die
Dichte dieses Modells wird an demselben **ganzen** Referenzpfad
ausgewertet. Die Abschaetzung beweist keine Synchronisation
zweier Bahnen mit denselben Kicks.

**Gemeinsamer Grenzwert.** Setze $t=\alpha n$,
skaliere Orte relativ zu $X_0$ mit $\sqrt\alpha$ und nehme
$\alpha H\to h\in[0,\infty]$. Der Kopf konvergiert zu
$Y_t=\varepsilon W_t$ mit Standard-Brownscher Bewegung.
Die gleichzeitig skalierte native Spur konvergiert zu der
zufaelligen Massverteilung

$$
\mu_t = M_0\int_{(t-h)_+}^{t}
        e^{-(t-s)}\,\delta_{Y_s}\,ds .
$$

Dies folgt unter dem freien Referenzgesetz aus
Gaussinkrementen als Brownschen Rasterwerten und
Riemannsummen, gleichmaessig auf kompakten Zeitintervallen
fuer Kopf und beschraenkt-Lipschitz-Readouts der Spur.
Die Spur ist eine deterministische Funktion der Pfaddaten;
der Totalvariationsvergleich uebertraegt deshalb die
gemeinsame Konvergenz. Fuer $h=\infty$ ist die Untergrenze null.
Die Spur zeichnet die Bewegung noch auf, stabilisiert sie
aber in diesem Grenzwert nicht. Der Ganzpfadvergleich setzt
den leeren Start voraus; er ist keine Aussage fuer die
rauschfreie Regel.

## Ein festes Anfangsgedaechtnis bleibt im Grenzwert keine Falle

Fuer $d\ge3$ gilt der gemeinsame Brownsche Grenzwert auch bei
untrunkierter Zeitgewichtung mit einer beliebigen festen endlichen
Anfangsspur $\nu$, die nicht mit $\alpha$ umskaliert wird.
Im Grenzwertspeicher kommt zu obigem Integral mit $h=\infty$
nur $e^{-t}\nu(\mathbb R^d)\delta_0$ hinzu. Der mikroskopische
Anfangsabschnitt kann von der freien Bahn stark abweichen; hier
wird kein Ganzpfadvergleich ab dem ersten Update behauptet.

Der alte Driftanteil ist $q^n b_\nu(X_n)$, $q=1-\alpha$.
Setze $U(x)=\sum_{j\ge0}E_{0,x}|b_\nu(S_j)|^2$.
Der Gradient der Gaussmischung, gefaltet mit endlicher Masse,
und damit jeder einzelne Summand sind stetig und verschwinden
im Unendlichen. Der L2-Dichteschaetzer aus dem eingefrorenen
Fall macht den Reihenrest gleichmaessig klein. Also ist
$U$ beschraenkt, stetig und verschwindet im Unendlichen.

Vergleiche bei festem $m$ mit einem Referenzprozess, der bis
$m$ exakt die Selbstwechselwirkung beibehaelt und erst danach
frei laeuft. In der relativen Entropie (Referenz gegen volle
Regel) tragen die Schritte vor $m$ nichts bei. Danach zahlt
der alte Drift hoechstens einen konstanten Faktor mal
$E[U(X_m)]$. Die hoechstens $m$ fruehen neuen Eintraege
haben pro Schritt Driftbetrag $O(m\alpha)$. Die spaeteren
Eintraege gehorchen unter diesem Referenzgesetz wieder der
freien Besuchsschranke. Fuer $N=O(1/\alpha)$ bleibt daher
aus allen neuen Eintraegen ein Entropiebeitrag
$O((1+m^2)\alpha)$.

Fuer festes $m$ geht das Anfangssegment bei $\alpha\to0$
gegen den mit $\nu$ eingefrorenen Kopf: $q^n\to1$ und die
neu geschriebene Masse ist hoechstens $M_0 m\alpha$.
Die bedingten Gaussmittelwerte konvergieren ueber diesen
festen Abschnitt gleichmaessig an gleichen Praefixen.
Danach geht $E[U(X_m)]$ fuer den eingefrorenen Kopf bei
$m\to\infty$ gegen null, weil er fast sicher entweicht.
Pinsker liefert somit im doppelten Grenzgang erst
$\alpha\to0$, dann $m\to\infty$ einen beliebig kleinen
Vergleichsfehler. Ein fester erster Abschnitt des
Referenzpfads verschwindet auf der diffusiven Skala.
Die skalierte alte Spur selbst geht gegen eine Punktmasse,
und das freie Riemannsummenargument gilt fuer die neuen
Eintraege. Damit traegt auch eine feste vorbereitete
Spur auf dieser Skala keinen gebundenen Kopf.

## Einordnung

[Horvath, Toth und Veto](https://arxiv.org/abs/1009.0401)
zeigen Diffusionsgrenzen fuer andere selbstabstossende
Modelle in transienten Dimensionen. Hier wird weder ein
neuer Brownscher Grenztyp behauptet noch deren Ergebnis
importiert: Das konkrete Resultat ist der Ganzpfadvergleich
bei nativer, schwacher Ablage in einem langsam vergessenden
Fenster, auch fuer vorzeichenwechselnde Gaussmischungen.
Die [festen Kontrollen](../../tests/test_fifo_open_space_slow_forgetting.py)
pruefen den Gaussmoment- und Entropiefaktor sowie die
Besuchsschranke ohne Stichprobensuche.

Weder die periodische Mittelung noch ihr naheliegender
offener Ersatz liefert in den behandelten Start- und Skalenregimen
zwei getrennte wechselwirkende Traeger. Eine andere
Skalierung braucht eine **positive** Vorhersage, dass die
Rueckwirkung auf der Beobachtungszeit nicht verschwindet.
Keine neue Paarregel oder Feldvariable wird daraus abgeleitet.
