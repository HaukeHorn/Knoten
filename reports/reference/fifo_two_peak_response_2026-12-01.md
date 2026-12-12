# Zwei stabile Maxima und eine lokale Antwort im Ein-Schreiber-Grenzwert

Stand: 2026-12-01. Analytischer Referenzfall auf dem periodischen
Ring des [abgeleiteten langsamen Abschlusses](fifo_slow_memory_averaging_2026-12-01.md).
Ein Schreiber, bestehende skalare Gaussfamilie, keine Zieltrajektorie.
Die Parameter sind eine geschlossene Vergleichswahl, nicht ein Fit
und nicht der registrierte FIFO-Anker.

## Das Ergebnis und sein Geltungsbereich

Knapp oberhalb einer expliziten Schwelle hat die langsame
Spurgleichung eine lokal attraktive Familie von Dichten mit
genau zwei gegenueberliegenden Maxima. Stabilitaet gilt bis
auf gemeinsame Rotation. Eine lokale Praeparation bei A
kann das Maximum bei B verschieben, obwohl die ganze Anfangsspur
bei B unveraendert ist. Dies ist ein positives raeumliches
Antwortsignal im *abgeleiteten* Ein-Schreiber-Modell.

Es sind noch keine zwei autonomen Knoten. Die Modulation
ist nahe der Schwelle schwach und sitzt auf einer gemeinsamen
Hintergrunddichte. Eine relative Peakverschiebung ist nicht
neutral; die langsame gemeinsame Phase ist der einzige
Positionsfreiheitsgrad der stationaeren Familie. Die Antwort
kommt aus der verteilten Besuchsstatistik desselben schnell
gemittelten Kopfs, nicht aus einem zweiten lokal erhaltenen
Feld- oder Schreibzustand. Offener Raum, endliche mikroskopische
Lebensdauern und physische Fernwirkung sind nicht geprueft.

## Geschlossene Vergleichswahl und Schwelle

Auf $\mathbb R/2\pi\mathbb Z$ werden Dichten auf normiertes
Haarmass $m$ bezogen. Sei $G_s$ der periodisierte normierte
Gauss mit $\widehat G_s(j)=e^{-s^2j^2/2}$. Waehle

$$
K=e^{3/2}G_2-G_1,qquad
\varepsilon^2=\tfrac12\log 2,qquad
p_j=e^{-\varepsilon^2 j^2/2}.
$$

Der Modus $j=1$ ist kompensiert. Fuer $j\ge2$ ist
$\widehat K_j=-e^{-j^2/2}(1-e^{-3(j^2-1)/2})$.
Die gewaehlte Rauschstaerke gibt $p_2=1/2$ und $p_4=1/16$.
Fuers eingefrorene stationaere Gesetz $\pi_\mu$ ist der
lineare Faktor um $m$
$T_j=-\eta j^2\widehat K_j/(e^{\varepsilon^2j^2/2}-1)$,
fuer $\dot\mu=\pi_\mu-\mu$ also $T_j-1$.
Bei $\eta_c=1/(-4\widehat K_2)$ gilt $T_2=1$.
Fuer $j\ge3$ ist $0<T_j<1$ mit gleichmaessigem Abstand
von eins: $v/(e^{\varepsilon^2v/2}-1)$ faellt streng, und
$|\widehat K_j/\widehat K_2|
\le e^{-(j^2-4)/2}/(1-e^{-9/2})$.
Durch Reflexion und Rotation ist nur das reelle
zweidimensionale Modenpaar $j=\pm2$ kritisch.

## Nichtlineare Saettigung und Stabilitaet

Schreibe $P_\mu^*$ fuer den eingefrorenen Kopf-Uebergang
auf Massen und $F(\mu)=P_\mu^*\mu-\mu$.
Dann gilt die exakte Identitaet
$F=(I-P_\mu^*)(\pi_\mu-\mu)$.
Auf masselosen Stoerungen ist $I-P_\mu^*$ wegen der
strikt positiven periodischen Gaussdichte invertierbar.
Die Fixpunktfrage ist damit dieselbe, ohne das stationaere
Gesetz durch eine Gibbs-Naeherung zu ersetzen.
Das Gesetz $\pi_\mu$ haengt lokal glatt von $\mu$ ab:
Der eingefrorene Uebergang ist als Operator glatt,
und sein stationaeres Gesetz folgt ueber den
gleichmaessig invertierbaren masselosen Resolventen.
Die Gaussglattung macht die Antworten glatt auch in der
Ortsvariablen. Damit kann man etwa in $C^2$ arbeiten.

Betrachte den reflexionsgeraden Ast mit Periode $\pi$,
setze $y=2x$ und schreibe die Dichte zu fuehrender
Ordnung als $1+2a\cos y+2b\cos 2y+\cdots$, mit
$b=O(a^2)$. Im Kopf-Pushforward verschiebt sich $y$ um
$c a\sin y+d_4 b\sin 2y+\cdots$,
mit $c=8\eta\widehat K_2$ und $d_4=16\eta\widehat K_4$.
Bei $\eta=\eta_c$ ist $c=-2$. Die zwei Fouriergleichungen
ergeben durch Mittelung der verschobenen Kosinusfunktionen

$$
\begin{aligned}
F_4 &= \tfrac1{16}[(1-d_4)b+4a^2]-b+O(a^4),\\
F_2 &= -\tfrac12(ab+a^3)+O(a^5)
\quad\text{am kritischen Gain}.
\end{aligned}
$$

Die Fehlerordnungen gelten nach Eliminieren der stabilen
Moden; der Modus 6 beginnt bei Ordnung $a^3$ und kann
die Gleichung fuer Modus 2 erst ab Ordnung $a^5$ aendern.
Im Modus 2 ist der allgemeine $ab$-Koeffizient vor dem
Gaussfaktor $c/2-d_4/2-cd_4/4$, der $a^3$-Koeffizient
$-c^2/8+c^3/16$. Beide sind bei $c=-2$ gleich $-1$.
Mit $\delta=\eta/\eta_c-1$ kommt der lineare Term
$\delta a/2$ hinzu. Der implizite Funktionssatz eliminiert
alle nichtkritischen Moden in der stationaeren Gleichung.
Schreibe $B_4=4/(15+d_4|_{\eta_c})>0$. Es folgt

$$
b=B_4a^2+O(a^4+|\delta|a^2),\qquad
a^2=\frac{\delta}{1+B_4}+O(\delta^2),\qquad \delta>0.
$$

Symmetrie unter $x\mapsto x+\pi/2$ wechselt das
Vorzeichen von $a$. Die Dichte hat wegen des fuehrenden
Kosinus und der kleinen $C^2$-Korrektur genau zwei Maxima
und zwei Minima. Die Maxima liegen bei gemeinsam passender
Phase an $0$ und $\pi$.

Die Stabilitaet betrifft die **langsame ODE**, nicht
die Iteration von $F$. Dazu eliminiere in $\pi_\mu-\mu$
die stabilen Gleichungen erneut; die fixen Dichten und
ihre obige Amplitude sind unveraendert. Die reduzierte
reflexionsgerade Gleichung hat linearen Term $\delta a$,
und wegen des gefundenen Astes kubischen Koeffizienten
$-(1+B_4)$. Ihr radialer Ableitungswert ist daher
$-2\delta+O(\delta^2)$. Das Schur-Komplement der
ODE-Linearisierung hat denselben Wert bei Eigenwert null;
das Einsetzen des kleinen radialen Eigenwerts aendert
ihn nur um $O(a^2)$ mal diesen Eigenwert
(beide Kreuzbloecke sind $O(a)$). Die ungerade
Translationsmode bleibt exakt null; das ganze uebrige
Spektrum bleibt links einer festen Schranke. Das
Gleichgewicht ist dadurch transversal stabil, und die
Rotationsfamilie lokal normalattraktiv. Die glatten
Normalrichtungen und einfache Neutralmode erlauben
die uebliche lokale Stabilitaet einer
[normalhyperbolischen Gleichgewichtsfamilie im Banachraum](https://doi.org/10.1090/S0002-9947-00-02503-4).
Insbesondere liegen Stoerungen mit $u(x+\pi)=-u(x)$
vollstaendig im schnell abklingenden Spektralteil.
Nur diese Stoerungen aendern die Peakpositionen
in erster Ordnung relativ zueinander.

## A lokal aendern, B gleich lassen

Sei $\psi\ge0$ eine nichtverschwindende glatte Funktion,
getragen in $|x|<\pi/6$ um A. Aendere die Anfangsdichte
nur dort um $-\zeta\psi'$, mit hinreichend kleinem $\zeta$,
also massenerhaltend und positiv. B bei $\pi$ bleibt
anfangs exakt gleich. Mit geradem $\psi$ und $\psi''(0)<0$
verschiebt dies auch das A-Maximum nach rechts fuer $\zeta>0$.
An der Gleichverteilung und bei
$\eta_c$ ist die Ableitung $D\pi_m$ eine Faltung mit
den Faktoren $T_j$. Die Aenderung der lokalen Steigung
der Zeitableitung bei B, pro $\zeta$, hat Vorzeichen plus:

$$
\partial_x(D\pi_m[-\psi'])(\pi)
=\int \psi(y)\Big[8\cos(2y)
       +2\sum_{j\ge3} j^2T_j \cos(j(\pi-y))\Big]m(dy)>0 .
$$

Der fuehrende Faktor ist mindestens vier, der
Summenrest im Betrag kleiner als zwei. Fuer diese
Schranke genuegt die obige Exponentialabschaetzung
und $j^2-4\ge 5+6(j-3)$ fuer $j\ge3$.
Die Ableitung bleibt durch Stetigkeit auch am
Zwei-Maxima-Ast fuer kleines positives $\delta$ strikt.
Ist $\rho_*''(\pi)<0$ die Kruemmung am B-Maximum,
erhaelt seine Anfangsgeschwindigkeit die Antwort
$-\partial_x(D\pi_{\rho_*}[-\psi'])(\pi)/\rho_*''(\pi)$
pro $\zeta$. Es ist ein lokaler Readout und keine
Umbenennung eines geaenderten B-Startsignals.
Die Groesse misst auch die Empfindlichkeit des
flachen Peaks; sie ist keine Kopplungskonstante
zwischen Teilchen. Fuer jedes feste $\delta>0$
gilt die Ableitung bei $\zeta=0$.

Bei [Coghi](https://doi.org/10.1088/1751-8121/ad9788)
gibt es bereits den Lokalisierungsuebergang einer
kontinuierlichen selbstwechselwirkenden Ringdiffusion.
Hier ist die konkrete Aussage ein Zweimaxima-Ast
mit gerichteter lokaler Praeparation im diskreten
Ein-Schreiber-Abschluss, kein Anspruch auf eine neue
allgemeine Mustertheorie. Die
[festen Kontrollen](../../tests/test_fifo_two_peak_response.py)
pruefen die zwei Fourierresiduen und das Vorzeichen
der Antwort, ohne Bahn- oder Parametersuche.
