# Ein ruhender Empfaenger als Positivkontrolle fuer den Paartest

Stand: 2026-12-12. Exakter klassischer Referenzvergleich. Kein neues
Grundmodell, kein Lauf und keine Herleitung aus FIFO.

**Messgroesse:** B ist anfangs in Ruhe und am gleichen Ort. Verglichen
werden zwei eingehende Geschwindigkeiten von A. Nach der Begegnung ist B wieder
in Ruhe, aber an einem anderen Ort; wie weit es versetzt wird, haengt
von A ab. B ohne A bleibt an seinem Ort. Damit ist eine bleibende
Paarantwort definiert, ohne Kraftparameter fuer die Traeger einzusetzen
und ohne B mit der vorbeilaufenden Anregung zu verwechseln.

## Warum die Identitaet der beiden Strukturen feststeht

Die bekannte Sinus-Gordon-Dynamik in einer Raumdimension ist
$\phi_{tt}-\phi_{xx}+\sin\phi=0$, in Einheiten mit Wellengeschwindigkeit
und linearer Vakuumfrequenz eins. Die Energiedichte
$(\phi_t^2+\phi_x^2)/2+1-\cos\phi$ erfuellt die lokale Bilanz mit Fluss
$-\phi_t\phi_x$; Zeitumkehr wechselt das Vorzeichen von $\phi_t$.
Beide Traeger sind Profile
dieser **einen** Dynamik, keine zusaetzlichen Teilchen mit Gesetz fuer
ihren Abstand. In der asymptotischen Trennung ist jeder Traeger an
seinem lokalen orientierten Feldsprung $+2\pi$ (Kink) bzw. $-2\pi$
(Antikink) erkennbar. Das sind keine elektrischen Ladungen.

Die [exakte Loesung, Cambridge Kapitel 1, Gleichung (1.48)](https://resolve.cambridge.org/core/services/aop-cambridge-core/content/view/D1FE6533BED322CCDED4B15062351B93/9781108429917c1_3-32.pdf/sinegordon_model.pdf#page=15)
lautet im Schwerpunktsystem $(t',x')$:

$$
\phi(t',x')=4\arctan\left(\frac{\sinh(\gamma v t')}
                                      {v\cosh(\gamma x')}\right),
\qquad \gamma=(1-v^2)^{-1/2},\quad 0<v<1.
$$

Vorgeschichte ist [Hirotas Mehrsolitonen-Arbeit](https://www.jstage.jst.go.jp/article/jpsj1946/33/5/33_5_1459/_article/-char/en)
(Verlagsabstract geprueft); die verwendete Loesung und Asymptotik stehen
im genannten Kapitel. Fuer grosse $|t'|$ liegen die Zentren bei
$\phi=\operatorname{sgn}(t')\pi$, also bei
$x'_{\pm}=\pm\gamma^{-1}\operatorname{arcosh}(|\sinh(\gamma v t')|/v)$.
Daraus folgt $x'_{\pm}=\pm(v|t'|+s+o(1))$ mit
$s=\gamma^{-1}\log(1/v)$. Der Kink B hat rechts vor der Kollision und
links danach positive Steigung. Sein Geschwindigkeitstag ist deshalb
in beiden Asymptoten $-v$; seine Gerade wechselt den Achsenabschnitt
von $+s$ zu $-s$. Der Antikink A hat die entgegengesetzte Verschiebung.
Es handelt sich nicht um eine gemeinsame Translation des Paars.

## B festhalten, nur A variieren

Schreibe $v=\tanh d$. Ein Boost der Rapiditaet $d$ bringt B zur Ruhe;
der Antikink A hat danach Rapiditaet $2d$ und Geschwindigkeit
$V_A=\tanh(2d)$. Fuer B gilt $x'+vt'=x/\gamma$, also

$$
\Delta x_B=2\log\tanh\left(\frac{\theta_A}{2}\right),
\qquad
\frac{d\Delta x_B}{d\theta_A}=\frac{2}{\sinh\theta_A}>0,
\qquad \theta_A=\operatorname{artanh}V_A>0.
$$

Hier ist $\Delta x_B$ der spaete Ruheort minus frueher Ruheort, kein
Fit und keine Zeitdauer. Fuer jede Wahl von $\theta_A$ lassen sich
die eingehenden Geraden von A und B durch eine gemeinsame Orts- und
Zeitverschiebung auf getrennt festgelegte Achsenabschnitte setzen:
Die entsprechende lineare Abbildung ist invertierbar, da die beiden
Geschwindigkeiten verschieden sind. B kann also in allen Armen am
selben fruehen Ruheort liegen, ohne die Variation von A aufzubrauchen.
Der Einzelkink mit diesem eingehenden Ort und derselben Geschwindigkeit
hat $\Delta x_B=0$.

## Was auf eine Memory-Regel zu uebertragen waere

Uebertragbar ist **der Vergleich**, nicht der eingebaute Sinusterm:
Markiere A und B durch ein lokal messbares Merkmal, kontrolliere Bs
eingehenden Zustand, und pruefe einen Ausschlag gegen B allein,
waehrend B auch nach dem Austausch weiter identifizierbar bleibt.
Der bekannte Vergleich kontrolliert B asymptotisch, nicht exakt in
einem endlichen Laborfenster. Fuer einen neuen Kandidaten braucht es
entweder dieselbe kontrollierte asymptotische Trennung oder eine
endliche Praeparation mit unveraendertem B und eigener Laufzeitkontrolle.
Die [orbitalen Stabilitaetssaetze von Munoz und Palacios](https://arxiv.org/abs/1801.09933)
sind kein allgemeiner Satz ueber den exakten Streuversatz bei
beliebig gestoerter Praeparation.

Das Modell nimmt Raum, periodische Vakuumstruktur und die reversible
Feldgleichung voraus. Es zeigt keine Bildung aus leerem Memory, keine
Bindung dieses Streupaars und keine Herleitung von Quantentheorie oder
Gravitation. Die [lokale Memory-Alternative](local_fifo_reversibility_gate_2026-12-12.md)
muss den Antworttest aus ihrer eigenen Regel bestehen.
