# Der Gauss-Austausch gibt einer Richtungsstruktur keine feste Groesse

Stand: 2026-12-12. Analytischer Ausschluss fuer eine definierte
Energielesart. Keine neue Modellregel, kein Ziellauf. Die Orientierung
wird absichtlich schon als normierter Vektor angenommen, um zu testen,
ob selbst diese guenstige Voraussetzung genuegt.

**Ergebnis.** In drei Raumdimensionen laesst sich eine topologische
Richtungsstruktur bei unveraendertem Label energetisch immer verkleinern.
Das gilt fuer den vollen Gauss-Austausch mit den archivierten L3-Verhaeltnissen,
nicht nur fuer seine Gradientennaeherung. Selbst wenn man eine erhaltene
interne Rotationsladung zulaesst, sinkt das globale Energieinfimum im
Sektor aus Hopf-Klasse und Ladung auf null.

## Die unabgekuerzte Skalierungsprobe

Sei $n:\mathbb R^3\to S^2$ glatt mit festem Richtungsrand $n_\infty$ und
$n-n_\infty\in L^2$. Als einfachste konservative Lesart eines
ausgerichteten Speicherreads verwende ausschliesslich

$$
E_J[n]=\frac14\iint J(x-y)|n(x)-n(y)|^2\,dx\,dy,
\qquad J=A G_{\sigma_a}-B G_{\sigma_r},
$$

wobei $G_\sigma$ der normierte Gausskernel der Breite $\sigma$ ist,
$\sigma_a>\sigma_r>0$ und $A\ge B\ge0$, $A>0$. Das Vorzeichen der
breiten Anziehung und der schmalen Repulsion entspricht $J=-K$;
$A,B$ sind die Integralmassen, nicht die Spitzenamplituden.
Die [archivierte L3-Wahl](../project/meta/preregistration/scalar_memory_rotating_wave_l3_stability_protocol_2026-08-22.md)
erfuellt im dreidimensionalen Vergleich $A/B=(7/2)\,3^3$, bis auf einen
gemeinsamen positiven Faktor. Weder $S^2$ noch diese Austauschkraft
sind hier aus der FIFO-Schreibregel hergeleitet.

Fuer den Fourier-Multiplikator der Energie gilt
$D(k)=A(1-e^{-\sigma_a^2|k|^2/2})-B(1-e^{-\sigma_r^2|k|^2/2})$.
Der ist fuer $k\ne0$ strikt positiv. Fuer $n_L(x)=n(x/L)$ ist
$E_J[n_L]=\frac{L^3}{2}\int D(k/L)|\widehat{n-n_\infty}(k)|^2\,dk$
in unitaerer Fourier-Normierung. Die Ableitung nach $L$ hat im
Integranden, abgesehen vom gemeinsamen Faktor $L^2/2$, das Vorzeichen von

$$
A\,g\left(\frac{\sigma_a^2|k|^2}{2L^2}\right)
-B\,g\left(\frac{\sigma_r^2|k|^2}{2L^2}\right),
\qquad g(s)=3(1-e^{-s})-2s e^{-s}.
$$

Weil $g(0)=0$ und $g'(s)=(1+2s)e^{-s}>0$, ist dies fuer $k\ne0$ strikt
positiv. Fuer jedes nichtkonstante Profil ist Schrumpfen damit eine echte
Abstiegsrichtung, bei unveraenderter Hopf-Klasse. Die Energie ist wegen
der Beschraenktheit von $D$ bei $L\downarrow0$ hoechstens von Ordnung
$L^3$. Damit gibt es kein nichtkonstantes lokales Energieminimum;
auch Stationaritaet scheitert, wenn Dilatation als Variation zulaessig
ist. Anders als beim
[klassischen Derrick-Argument](https://doi.org/10.1063/1.1704233)
wurde keine Ableitungsentwicklung des Kernels vorausgesetzt. Ein
Wechsel zu $A<B$ zerstoert dagegen die nichtnegative zweite Variation
der homogenen Ausrichtung: $D(k)\to A-B<0$ bei grossen $|k|$.

## Warum eine Rotationsladung allein nicht genuegt

Ergaenze fuer diesen Test die positive lokale kinetische Energie
$\frac12\int|\pi|^2 dx$ mit $\pi\perp n$ und die interne Ladung
$Q=\int \pi\cdot(n_\infty\times n)\,dx$. Ein starr rotierendes,
formfest mitgeschrumpftes Profil kann bei festem $Q$ einen wachsenden
kinetischen Beitrag liefern. Man darf daraus aber nicht folgern, dass
die Ladung an der Topologie gebunden bleibt.

Waehle neben einem kompakten Hopf-Profil ein disjunktes,
topologisch triviales Paket. Fuer $n_\infty=e_3$ sei es
$n=(h_R,0,\sqrt{1-h_R^2})$ mit $h_R(x)=R^{-1}f((x-b_R)/R)$ und
festem, glattem, kompakt getragenem $f\not\equiv0$. Die Trennung
$b_R$ wird so gewaehlt, dass beide Stuetzen disjunkt bleiben. Am
Paket ist $I_R=\int |e_3\times n|^2\,dx=R\int f^2$. Mit
$\pi=(Q/I_R)e_3\times n$ nur im Paket traegt es dieselbe vorgegebene
Ladung bei kinetischer Energie $Q^2/(2I_R)=O(R^{-1})$. Aus
$0\le D(k)\le A\sigma_a^2|k|^2/2$ folgt auch fuer den Austausch
$E_J[n]\le C\|\nabla n\|_2^2=O(R^{-1})$.

Verkleinere gleichzeitig das Hopf-Profil bei $\pi=0$. Das Paket ist
zum Randwert kontrahierbar und aendert seine Hopf-Klasse nicht. Da
$E_J^{1/2}$ die Dreiecksungleichung fuer die Abweichungen vom Randwert
erfuellt, gehen auch unter der vollen nichtlokalen Kopplung beide
Energieanteile zusammen gegen null. Ein etwaiger rotierender Knoten
waere also kein globaler Energieminimierer bei gegebenem $Q$ und
gegebener Hopf-Klasse. Metastabilitaet oder eine dynamische Barriere
sind mit diesem Vergleich nicht widerlegt.

Das unterscheidet den Ansatz von
[Skyrme-Faddeev-Referenzen mit eigener Stabilisierung](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.81.4798)
und dem energetischen Test gegen freie Ladungstraeger bei
[Colemans Q-Balls](https://www.sciencedirect.com/science/article/abs/pii/0550321386905201).
Ein lokales Vektorgedaechtnis bleibt eine offene Richtungsentscheidung.
Wer sowohl eine feste Ausdehnung als auch lokal gebundene Ladung
beansprucht, muss beide Auswege (Schrumpfen und Abgabe der Ladung)
mit Mechanismen aus derselben Regel kontrollieren. Eine weitere
Abstimmung desselben Gauss-Austauschs behebt dieses Hindernis nicht.
