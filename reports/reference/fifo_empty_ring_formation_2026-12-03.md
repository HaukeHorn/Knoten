# Zwei Spurmaxima entstehen auch aus leerem FIFO

Stand: 2026-12-03. Anschluss an den
[relativen Ringast](fifo_relative_peak_bifurcation_2026-12-03.md)
und seine [vorbereitete Lebensdauer](fifo_relative_peak_persistence_2026-12-03.md).
Analytische Erstbildung, keine Zielbahn und kein Parameterscan.

## Was aus dem leeren Start folgt

Fixiere die Ringparameter so, dass bei Gleichverteilung nur
das Modenpaar $j=\pm2$ den positiven Exponenten $\delta$ besitzt.
Die restlichen masselosen Moden besitzen eine strikt negative
Spektralluecke. Das gilt auch fuer feste Punkte knapp hinter dem
relativen Uebergang der staerker verrauschten
[Ringwahl](fifo_relative_peak_bifurcation_2026-12-03.md):
Dort ist der Exponent der ersten Mode an der Gleichverteilung
noch negativ. Die Parameter werden hier nicht mit $\alpha$ nachgeregelt.

Beginne mit leerem FIFO und festem Kopf $X_0$.
Setze $q=1-\alpha$, $t=n\alpha$ und waehle die native FIFO-Laenge
so, dass $\alpha H\ge C_H\log(1/\alpha)$ mit festem
$C_H>1/(2\delta)$. Dann setzt die Trunkierung mit
Wahrscheinlichkeit gegen eins erst nach dem hier betrachteten
Erstbildungsfenster ein. Schreibe $U_{2,n}$ fuer den zweiten
Fourierkoeffizienten der **rohen** Spur.

Fuer jedes feste $0<\gamma<1/2$ sei $\tau_\gamma$ die
erste langsame Zeit mit $|U_{2,n}|\ge\alpha^\gamma$. Dann

$$
\tau_\gamma-\frac{1/2-\gamma}{\delta}\log(1/\alpha)
\ \Longrightarrow\ -\frac1\delta\log|Z|,
\qquad
\operatorname{Var}(\Re Z)=\operatorname{Var}(\Im Z)
=\frac{1+p_2}{4\delta(1-p_2)} .
$$

$Z$ ist ein zentrierter isotroper komplexer Gausswert mit
unabhaengigen reellen Komponenten und $p_2=e^{-2\varepsilon^2}$.
Die entstehende gemeinsame Orientierung, $-\arg Z/2$ modulo
$\pi$, ist gleichverteilt und unabhaengig von der Zeitverschiebung
im Grenzgesetz. Das gilt trotz festem $X_0$.

Fuer jede hinreichend kleine, aber **feste** Schwelle $b>0$
erreicht $|U_{2,n}|=b+O(\alpha)$ mit hoher Wahrscheinlichkeit
erstmals bei

$$
\tau_b=\frac{1}{2\delta}\log(1/\alpha)+O_P(1).
$$

An diesem Zeitpunkt sind auch zwei Maxima in einer einmal
festgelegten Gaussglaettung vorhanden. Ihre fuehrende Form
ist die zweite Mode, nicht bereits der Ast mit verschobenem
Abstand. Die Rechnung zeigt die spontane **Erstbildung**,
nicht die spaetere Satteldurchquerung oder eine Lebensdauer
ab diesem unpraeparierten Start.

## Weshalb die alternde Anfangsmasse den Test nicht verfaelscht

Bis zum ersten Randverlust ist die Spurmasse exakt $1-q^n$.
Sei $m$ das normierte Haarmass und
$u_n=\mu_n-(1-q^n)m$. Eine uniforme Spurmasse traegt
keine Kraft bei. Der Kopf liest damit exakt die masselose
Spur $u_n$, und das native Update lautet

$$
u_{n+1}=q u_n+\alpha(\delta_{X_{n+1}}-m),\qquad u_0=0.
$$

Der zugehoerige gemittelte Drift $G(u)=\pi_u-m-u$ ist
autonom, mit $G(0)=0$. Insbesondere ergibt jeder feste
langsame Zeithorizont im Mittelungsgrenzwert nur die
gleichmaessig anwachsende Masse. Die Bildung entsteht
erst, weil sich eine kleine zufaellige Modenamplitude auf
einer mit $\log(1/\alpha)$ wachsenden Zeitskala verstaerkt.

## Verstaerkter Zufallskeim

Arbeite in $H^{-2}$ der masselosen Spuren. Schreibe
$\mathcal A=DG(0)$ und $E,S$ fuer den zweiten Modenraum
und den stabilen Rest. Wegen der Translationssymmetrie
ist $\mathcal A$ diagonal mit reellen Fourierwerten.
Der geglaettete Einfluss der Spur auf den periodischen
Gaussuebergang macht $G$ lokal zweimal stetig differenzierbar.
Die [Poisson-Zerlegung](fifo_two_peak_detection_2026-12-02.md)
gibt nach der beschraenkten Zustandskorrektur
$Y_n=u_n+\alpha h_{u_n}(X_n)$ eine Rekursion

$$
Y_{n+1}=(I+\alpha\mathcal A)Y_n+\alpha M_{n+1}
       +\alpha O(\|Y_n\|^2)+O(\alpha^2).
$$

$h_u=P_u g_u$ ist in der Spurnorm Lipschitz;
$M_{n+1}=g_{u_n}(X_{n+1})-P_{u_n}g_{u_n}(X_n)$
ist eine beschraenkte Hilbert-Martingaldifferenz.
Die Korrektur nutzt nur die Differenz im Altersschritt
$\|u_{n+1}-u_n\|=O(\alpha)$; der Anfangswert von $Y$
ist $O(\alpha)$.

Mit $\ell=1+\alpha\delta$ liefert die lineare Rekursion
den gewichteten Keim
$\sqrt\alpha\sum_{j<n}\ell^{-(j+1)} EM_{j+1}$.
Auf jedem festen langsamen Intervall ist $u$ wegen derselben
Zerlegung und Gronwall $O_P(\sqrt\alpha)$.
Die vorhersagbare Varianz kann folglich beim uniformen
eingefrorenen Kopf gemittelt werden; eine zweite
Poisson-Zerlegung beseitigt die verbleibende Zeitmodulation.
Dort hat der Test $e^{-2ix}$ Poissonprofil
$e^{-2ix}/(1-p_2)$, bis auf eine Konstante.
Die stationaere Ein-Schritt-Varianz je reeller
Komponente ist $(1+p_2)/(2(1-p_2))$;
die Kreuzvarianz verschwindet. Die
[Martingal-Grenzaussage](https://arxiv.org/abs/0712.1929)
gilt mit dem Gewicht $e^{-\delta t}$. Jenseits eines
festen langsamen Intervalls $T$ ist der quadratische
Martingalrest uniform $O(e^{-2\delta T})$, also ergibt
die Integration bis unendlich den oben angegebenen
$Z$-Keim.

Die Kontrolle der Nichtlinearitaet reicht bis zur ersten
kleinen Schwelle. Details der Normabschaetzung: Teile
die Variationsformel durch $\sqrt\alpha\,\ell^n$.
Der gewichtete Martingalpfad hat beschraenktes
$L^2$-Maximum. Auf $E$ ist die propagierende Matrix nach
dieser Normierung eins; auf $S$ hat sie Norm
$1-c\alpha$ und ihre Differenz zu eins ist $O(\alpha)$.
Partielle Summation begrenzt daher auch das Maximum
der gewichteten stabilen Martingalfaltung.
Solange die normierte Bahn unter einer festen Schranke $L$
bleibt, ist ihr normierter quadratischer Rest hoechstens
$C L^2\sqrt\alpha\,\ell^n$ (geometrische Summe).
Stoppen an $L$ und die lineare Maximalschranke zeigen,
dass die normierte Bahn beschraenkt in Wahrscheinlichkeit
bleibt, solange $\sqrt\alpha\ell^n=O(\alpha^\gamma)$.
Der quadratische Fehler geht dann gleichmaessig gegen
null. Der lineare stabile Anteil hat an jedem festen
Zeitindex Varianz $O(\alpha)$; dieselbe
Martingalfaltung kontrolliert sein Maximum auf einem
festen langsamen Fenster um die Schwelle.

So konvergiert auf jedem festen Intervall zentrierter
Zeiten die durch $\alpha^\gamma$ geteilte zweite Mode
zum Profil $s\mapsto e^{\delta s}Z$.
Ein frueherer Treffer verschwindet im Grenzgang
$s\to-\infty$ durch die gewichtete Maximalschranke;
ein zu spaeter durch $|Z|>0$ fast sicher.
Das Profil kreuzt die Einheitsgrenze strikt, also
folgen die Ersttrefferzeit und die zufaellige Phase.
Der stabile Rest ist am Treffer $o_P(\alpha^\gamma)$.

## Von der kleinen Schwelle zu sichtbarer Form

Starte die Variation erneut am Treffer von $\alpha^\gamma$.
Der lineare Referenzbetrag ist jetzt $r_j=\alpha^\gamma\ell^j$.
Konditional auf die bisherige Bahn kostet das neue
Martingal relativ zu dieser Amplitude
$O_P(\sqrt\alpha/\alpha^\gamma)=o_P(1)$.
Die gleiche quadratische Rechnung ist bis $r_j\le2b$
uniform $O(b)$ relativ; genauer ist der Fehler an
Schritt $j$ in der Spurnorm $O(r_j^2)+o_P(r_j)$.
Bei hinreichend kleinem festem $b$ bleibt daher die
tatsaechliche zweite Mode ein einheitlich positiver
Anteil von $r_j$. Sie kreuzt $b$ innerhalb einer
beschraenkten langsamen Zeit um
$\log(b/\alpha^\gamma)/\delta$ nach dem ersten Treffer.
Dies gibt die angegebene logarithmische Zeit fuer
sichtbare Form. Am Treffer kostet der stabile Rest
$O(b^2)+o_P(b)$; feste Gaussglaettung uebertraegt diese
Schranke nach $C^2$. Der fuehrende Kosinus hat zwei
nichtentartete Maxima, die bei kleiner relativer
Stoerung erhalten bleiben. Das ist eine Aussage
ueber die Diagnoseglaettung, nicht ueber punktweise
Maxima einer atomaren Spur.

[Bakhtins Austrittsrechnung](https://arxiv.org/abs/math/0701569)
ist die bekannte logarithmische Parallele fuer eine
direkt durch kleine Diffusion gestoerte instabile
Ruhelage. Hier stammt die kleine Stoerung dagegen
aus einem schnell mischenden diskreten Einzelkopf;
kontrolliert werden leerer Start, langsame Zeit,
die zweidimensionale Orientierungswahl und der native Altersrand.
Die [festen Kontrollen](../../tests/test_fifo_empty_ring_formation.py)
pruefen den masselosen Start, die gewichtete Varianz
und die logarithmische Skalenrechnung ohne Zielbahn.
