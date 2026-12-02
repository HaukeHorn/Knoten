# Der A-auf-B-Test mit endlichem Schreiberrauschen

Stand: 2026-12-02. Anschluss an den
[Zwei-Maxima-Ast](fifo_two_peak_response_2026-12-01.md).
Geprueft werden ein fest gewaehlter Punkt knapp oberhalb der
dortigen Schwelle und ein festes langsames Zeitfenster auf
demselben Ring. Kein Ziellauf, keine Parameteranpassung.

## Ein lokales Messsignal fuer eine atomare Spur

Sei $\rho_*$ eine stationaere Dichte des Zwei-Maxima-Astes
mit festgelegter gemeinsamer Orientierung
(Maxima bei $0$ und $\pi$). Schreibe
$\mu_*=\rho_* m$ fuer das ganze Mass der Spur. Nutze als Eingriff
$\mu_*+\zeta\nu$ mit $\nu=-\psi' m$, wobei $\psi$ nur bei A
getragen und wie im Zwei-Maxima-Test gewaehlt ist. Der
Messwert sei $R_B(\mu)=\langle f_B,\mu\rangle$ mit
$f_B=-\chi'$, $\chi$ glatt, nichtnegativ und eng um B bei
$\pi$ getragen. Das liest die lokale Steigung im Mittel
statt ein Maximum der atomaren Spur vorauszusetzen.

Sei $A=D\pi_{\mu_*}-I$ die Linearisierung der langsamen ODE.
Die positive Ableitung der lokalen Steigung im Zwei-Maxima-Test
erlaubt $\chi$ so zu waehlen, dass
$\Gamma=\langle f_B,D\pi_{\mu_*}\nu\rangle>0$.
Die unveraenderte Anfangsspur bei B bedeutet
$\langle f_B,\nu\rangle=0$. Daher ist fuer kleines festes
$T>0$ die Vorhersage

$$
s_T=\langle f_B,e^{TA}\nu\rangle=\Gamma T+O(T^2)>0 .
$$

Bei Gain null lautet der langsame Operator $-I$ und
derselbe Ausdruck ist exakt null: Der Schreiber ist immer
noch vorhanden, aber seine Verteilung reagiert nicht auf A.
Diese Kontrolle behauptet kein lokal autonomes Feld bei B.

## Ergebnis fuer endliches FIFO

Seien $q=1-\alpha$, $H$ die native gefuellte FIFO-Laenge
und $q^H=o(\sqrt\alpha)$. Die Kraft liest die **rohe**
Spur mit Masse $1-q^H$. Nur zur Auswertung sei
$\widetilde\mu_n$ deren Normierung auf Masse eins.
Fuer zwei deterministisch praepartierte Arme, einen mit
$\zeta=b\sqrt\alpha$ und einen mit $\zeta=0$, und
unabhaengige spaetere Innovationen gilt

$$
\frac{R_B(\widetilde\mu_{\lfloor T/\alpha\rfloor}^{(b)})
      -R_B(\widetilde\mu_{\lfloor T/\alpha\rfloor}^{(0)})}
     {\sqrt\alpha}
\ \Longrightarrow\ N(b s_T,,2 V_T),\qquad V_T>0 .
$$

Die Anfangsfenster koennen so gewaehlt werden, dass **jede**
Altersmarke ausserhalb von A, also auch in B, in beiden
Armen identisch ist. Man zerlegt die Quantilachse in
Intervalle mit den normierten nativen Altersgewichten
als Laengen und setzt jeden Slot auf sein Mittelquantil.
Die Dichten haben dieselbe kumulative Masse vor und nach A;
ausserhalb A stimmen deshalb ihre Quantilorte ueberein
(den Ringschnitt ausserhalb A waehlen). Der Kopf wird in
beiden Armen gleich gesetzt. Weil das hoechste Gewicht
$O(\alpha)$ ist, kostet diese Wahl in $W_1$ insgesamt
$O(\alpha)$: pro Intervall hoechstens sein Gewicht
mal seine Ortsbreite, deren Summe durch den Ringumfang
beschraenkt ist. Das ist eine zulaessige Praeparation,
kein Nachweis autonomer Formation des Anfangsfensters.

Fuer kleine positive Eingriffe betraegt die deterministische
Separation mindestens $\zeta s_T/2$. Die unten abgeleitete
quadratische Fehlerschranke begrenzt die Wahrscheinlichkeit
eines falschen Vorzeichens daher durch
$C_T(\alpha+(q^H)^2)/(\zeta^2 s_T^2)$.
Insbesondere gelingt die Entscheidung mit Wahrscheinlichkeit
gegen eins, wenn $\sqrt\alpha=o(\zeta)$ und $\zeta\to0$.
Auf der Skala
$\zeta=b\sqrt\alpha$ konvergiert sie dagegen zur
endlichen Vorhersage $\Phi(b s_T/\sqrt{2V_T})$.
Bei $\zeta=o(\sqrt\alpha)$ verschwindet fuer diesen
Readout die Verschiebung des Grenzgesetzes. Das ist keine
Optimalitaetsaussage fuer alle moeglichen Bahnstatistiken.

## Kontrolle der Fluktuation

Arbeite in $H^{-2}$ auf dem Ring. Punktmassen sind darin
gleichmaessig beschraenkt und Lipschitz in ihrem Ort:
die Fourierabschaetzung summiert
$\sum_j j^2/(1+j^2)^2<\infty$. Daher reicht die
Quantilpraeparation auch in diesem Raum. Die glatten
Kernelableitungen paaren stetig mit $H^{-2}$, sodass die
eingefrorenen Kopfgesetze in Totalvariation Lipschitz in
der Spur sind. Die periodisierte Gaussdichte minorisiert
alle Uebergaenge gleichmaessig. Wie im
[Mittelungsbeweis](fifo_slow_memory_averaging_2026-12-01.md)
loest man deshalb die Poisson-Gleichung fuer die
jetzt Hilbert-wertige Ablage:

$$
(I-P_\mu)g_\mu(x)=\delta_x-\pi_\mu .
$$

Der Operator auf Funktionen modulo Konstanten kontrahiert
in Oszillationsnorm auch fuer Hilbertwerte: Die gemeinsame
Masse faellt weg und der Durchmesser der konvexen Huelle
steigt nicht. Normiere $g_\mu$ an einem festen Ort.
Resolvente und Parameterdifferenz machen $g_\mu$ beschraenkt
und Lipschitz in der Spur. Man kann den tatsaechlichen
eingefrorenen Uebergang mit Gain $\eta(1-q^H)$ benutzen;
alle Konstanten bleiben gleichmaessig. Die Abweichung von
Gain $\eta$ und der Altersrand liefern in der langsamen
Gleichung gemeinsam $O(q^H)$.

Die Summe der Poissonreste zerfaellt in die Martingaldifferenzen
$g_\mu(X_{n+1})-P_\mu g_\mu(X_n)$ und ein Teleskop
mit Fehler $O(1+N\alpha)$ bis Update $N$.
Die Hilbert-Martingalmaximalungleichung und Gronwall
geben damit fuer jedes feste Zeitintervall den maximalen
$L^2$-Fehler der Spur zur langsamen ODE
$O(\sqrt\alpha+q^H)$ mit der obigen Praeparation.
Insbesondere rechtfertigt dies die Vorzeichenentscheidung
fuer $\zeta\gg\sqrt\alpha$.

Fuer die Fluktuationsskala setze $f_t=e^{(T-t)A^*}f_B$ und
$N=\lfloor T/\alpha\rfloor$.
Der gefrorene Uebergang ist in der $H^{-2}$-Spur glatt;
Invarianz und die masselose Resolvente ergeben zweimal
stetig differenzierbares $\pi_\mu$ lokal bei $\mu_*$.
Diskrete partielle Summation gegen $f_t$ hebt die
linearisierte Drift auf (weil $\partial_t f_t=-A^* f_t$).
Nach Division der Spurabweichung durch $\sqrt\alpha$
bleibt als Zufallsterm

$$
\sqrt\alpha\sum_{0\le n<N}
\left\langle f_{n\alpha},
g_{\widetilde\mu_n}(X_{n+1})-
P_{\widetilde\mu_n}g_{\widetilde\mu_n}(X_n)\right\rangle .
$$

Im Zufallsterm sind $P$ und $g$ beim tatsaechlichen Gain
$\eta(1-q^H)$ gemeint. Das Teleskop ist $O(\sqrt\alpha)$, die aufsummierte
quadratische Driftabweichung ist im Erwartungswert
$O(\sqrt\alpha)$, und der Altersrand ist $o(1)$.
Das Vorausrechnen der Anfangsabweichung liefert
$b\langle f_0,\nu\rangle$. Fuer die Varianz definiere
$g_*^{f_t}=\langle f_t,g_{\mu_*}\rangle$ und setze

$$
V_T=\int_0^T\int
\operatorname{Var}_{P_{\mu_*}(x,\cdot)}(g_*^{f_t})
\,\pi_{\mu_*}(dx)\,dt .
$$

Die Parameterabweichung der bedingten Varianzen ist
in der aufsummierten quadratischen Variation $o_P(1)$.
Die dann eingefrorene, zeitabhaengige Varianzfunktion
kann mit derselben Poisson-Zerlegung gemittelt werden:
Sie ist Lipschitz in der langsamen Zeit, und der
tatsaechliche Uebergang unterscheidet sich gleichmaessig
in Totalvariation in Wahrscheinlichkeit vom eingefrorenen
auf diesem Fenster. Konvergenz der vorhersagbaren
Variation und die beschraenkten Spruenge geben den
[Martingal-Grenzwert](https://arxiv.org/abs/0712.1929).
$V_T$ ist positiv, da $f_T=f_B$ nicht konstant ist,
das zugehoerige Poisson-Profil nicht konstant sein kann
und jede gefrorene Gaussdichte vollen Traeger hat.
Stetigkeit in $t$ uebertraegt das auf ein Zeitintervall.
Zwei getrennte Innovationsfolgen addieren die Varianzen.

[Benaim und Raimond](https://arxiv.org/abs/0907.5468)
leiten Fluktuationsgrenzen fuer zeitgemittelte
kontinuierliche selbstwechselwirkende Diffusionen her.
Hier geht es um einen kurzen festen Beobachtungszeitraum,
exponentielle FIFO-Gewichte, einen diskreten Kopf
und einen lokal praepartierten Kontrast in B.
Die [festen Kontrollen](../../tests/test_fifo_two_peak_detection.py)
pruefen die Quantilpraeparation und die explizite
Varianz im kraftfreien Fourierfall ohne Zielbahn.

**Konsequenz.** Der vorhandene A-auf-B-Befund hat jetzt
eine endliche, falsifizierbare Aufloesung und einen
transportgleichen Nullvergleich. Das Messfenster ist
nicht die Lebensdauer zweier Knoten: Schwelle und Ring
bleiben fest, und die gemittelte Ankunftsverteilung
bleibt der erklaerende Kanal.
