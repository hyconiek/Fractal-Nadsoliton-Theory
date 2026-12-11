# FIN: badanie geometrii sferycznej i hipotezy pełnej kuli
## Zbiorczy raport wstępny

Data: 2026-12-11  
Repozytorium: `hyconiek/Fractal-Nadsoliton-Theory`  
Status: badanie eksploracyjne; nie jest zmianą ścisłego rdzenia FIN ani dowodem fizycznej geometrii nadsolitona.

---

## 1. Pytanie badawcze

Czy cykliczna geometria występująca w obecnym dyskretnym modelu FIN jest strukturą fundamentalną, czy może stanowić szczególny przekrój, sektor lub przybliżenie większej struktury sferycznej?

Rozważane są trzy hipotezy:

1. **Geometria pierścieniowa jest fundamentalna.** Obecny cykliczny graf opisuje właściwą geometrię badanego sektora.
2. **Pierścień jest przekrojem struktury sferycznej.** Cykliczny model opisuje ograniczony podzbiór stopni swobody większego układu.
3. **Pierścień i sfera są przypadkami szczególnymi.** Obie geometrie wynikają z bardziej ogólnej konstrukcji, np. grafu, kompleksu komórkowego lub geometrii z refinacją.

Hipotezy te są konkurencyjne. Żadna nie została na tym etapie wykazana.

## 2. Co oznaczają okrąg, sfera i kula?

Należy rozróżnić trzy obiekty:

- Okrąg (S^1): jednowymiarowa rozmaitość.
- Sfera (S^2): dwuwymiarowa powierzchnia.
- Kula (B^3): trójwymiarowy obszar wraz z wnętrzem i brzegiem (S^2).

Zastąpienie cyklu przez sferę dodaje kierunki kątowe. Zastąpienie sfery pełną kulą dodaje stopnie swobody radialne. To są różne rozszerzenia matematyczne.

## 3. Punkt wyjścia: obecny dyskretny rdzeń

W przejrzanej dokumentacji rdzeń dyskretny jest opisywany przez zbiór indeksów cyklicznych:

[
V=\mathbb{Z}/12\mathbb{Z}
]

oraz operator postaci:

[
A=sI-W.
]

Odległość cykliczna ma postać:

[
d(i,j)=\min(|i-j|,12-|i-j|).
]

W dokumentacji analizowany jest także mod naprzemienny (j=6). To jest struktura grafowa w przestrzeni indeksów. Sama w sobie nie dowodzi, że fizyczny nadsoliton ma kształt okręgu.

W badaniu zachowano ścisły kernel roboczy:

[
K_{\mathrm{strict}}(d)=
\frac{\cos(0.18575d+0.1625)}{1+d^{1.8}}.
]

Nie należy utożsamiać geometrii indeksów z geometrią fizyczną bez dodatkowego wyprowadzenia.

## 4. Pierwszy kandydat niecykliczny: dwunastościan foremny

Dwunastościan foremny ma 12 wierzchołków, 30 krawędzi i 20 ścian. Jego graf wierzchołków jest naturalnym niecyklicznym porównaniem dla 12-cyklu. Wierzchołki leżą na sferze opisanej.

Zalety tego wyboru:

- zachowuje liczbę 12 wierzchołków;
- wprowadza znacznie bogatszą symetrię niż cykl;
- pozwala badać, jak zmiana relacji sąsiedztwa wpływa na widmo;
- stanowi punkt startowy dla refinacji sferycznej siatki.

Ograniczenie: dwunastościan jest tylko bardzo grubą dyskretyzacją sfery. Nie jest samą ciągłą sferą i nie rozstrzyga o fizycznym kształcie nadsolitona.

### 4.1. Co pokazały pierwsze porównania?

Pierwsze obliczenia eksploracyjne wskazywały, że operator na grafie sferycznym ma inne krotności wartości własnych niż operator na cyklu. W poprzedniej notatce pojawiły się konkretne liczby dla widma 12-wierzchołkowego grafu. Nie zachował się jednak wystarczający, odtwarzalny opis konstrukcji tego operatora i normalizacji.

**Wniosek metodologiczny:** tych wcześniejszych wartości liczbowych nie należy traktować jako wyników potwierdzonych. Zostały wyłączone z podstawy wnioskowania. W dalszych badaniach każdy operator musi mieć jawnie podaną macierz, miarę, normalizację i kod.

## 5. Dwa różne operatory sferyczne

W toku badania rozdzielono dwie konstrukcje, które wcześniej łatwo było pomylić.

### 5.1. Lokalny operator Laplace'a-Beltramiego

Na ciągłej sferze o promieniu (R) harmoniczne sferyczne spełniają:

[
-\Delta_{S^2}Y_{\ell m}
=
\frac{\ell(\ell+1)}{R^2}Y_{\ell m}.
]

Dla każdego (ell) krotność wynosi:

[
g_\ell=2\ell+1.
]

Pierwsze poziomy mają zatem krotności:

[
1,3,5,7,9,\ldots
]

To jest wzorcowe widmo lokalnego operatora różniczkowego na sferze.

### 5.2. Nielokalny operator integralny z kernelem FIN

Można zamiast operatora Laplace'a zdefiniować na sferze operator integralny:

[
(Tf)(x)=
\int_{S^2}
K(\arccos(x\cdot y))f(y)\,d\Omega_y.
]

Jest on rotacyjnie niezmienniczy, jeśli kernel zależy wyłącznie od kąta między punktami. Z twierdzenia Funk-Heckego wynika, że harmoniczne sferyczne diagonalizują taki operator:

[
\mu_\ell=
2\pi\int_{-1}^{1}
K(\arccos t)P_\ell(t)\,dt,
]

gdzie (P_\ell) to wielomian Legendre'a.

Dla operatora typu Dirichleta:

[
A=\mu_0I-T
]

wartości własne są równe:

[
\lambda_\ell=\mu_0-\mu_\ell,
]

a krotności nadal wynoszą (2\ell+1).

Ważne: krotności wynikają z symetrii rotacyjnej sfery i wyboru kernela strefowego. Nie są same w sobie dowodem, że FIN wymaga sferycznej ontologii.

## 6. Eksperyment ciągły S² z zachowaniem ścisłego kernela

Aby zdefiniować kernel kątowy, przyjęto jawną konwencję:

[
d=\frac{6\theta}{\pi},\qquad 0\leq\theta\leq\pi.
]

W ten sposób kąt antydiametralny (	heta=\pi) odpowiada maksymalnej odległości 6 w 12-cyklu.

Następnie użyto bez zmiany postaci kernela:

[
K(\theta)=
\frac{\cos(0.18575\cdot 6\theta/\pi+0.1625)}
{1+(6\theta/\pi)^{1.8}}.
]

**Zastrzeżenie:** mapowanie (d=6\theta/\pi) jest konwencją modelową, a nie wyprowadzonym twierdzeniem FIN. Inna mapa odległości może dać inne widmo.

### 6.1. Metoda numeryczna

Całki Funk-Heckego obliczono kwadraturą Gaussa-Legendre'a. Kod wykorzystuje wyłącznie standardową bibliotekę Pythona.

### 6.2. Wyniki dla 2048 węzłów kwadratury

| (ell) | Krotność (2\ell+1) | (mu_\ell) | (lambda_\ell=\mu_0-\mu_\ell) | (ell(\ell+1)) |
|---:|---:|---:|---:|---:|
| 0 | 1 | 1.954247120344 | 0 | 0 |
| 1 | 3 | 1.000429083474 | 0.953818036870 | 2 |
| 2 | 5 | 0.439131550123 | 1.515115570221 | 6 |
| 3 | 7 | 0.228241276196 | 1.726005844148 | 12 |
| 4 | 9 | 0.119747138129 | 1.834499982215 | 20 |
| 5 | 11 | 0.068321413589 | 1.885925706754 | 30 |
| 6 | 13 | 0.038629055067 | 1.915618065277 | 42 |
| 7 | 15 | 0.023493503790 | 1.930753616554 | 56 |

### 6.3. Kontrola zbieżności kwadratury

| Liczba węzłów | (lambda_1) | (lambda_2) | (lambda_3) |
|---:|---:|---:|---:|
| 128 | 0.953818083412 | 1.515115570250 | 1.726005890761 |
| 256 | 0.953818042710 | 1.515115570222 | 1.726005849990 |
| 512 | 0.953818037592 | 1.515115570221 | 1.726005844870 |
| 1024 | 0.953818036950 | 1.515115570221 | 1.726005844228 |
| 2048 | 0.953818036870 | 1.515115570221 | 1.726005844148 |

Wyniki są stabilne numerycznie do pokazanej precyzji.

### 6.4. Interpretacja

Operator jest ograniczony i nielokalny. Wartości (lambda_\ell) zbliżają się do (mu_0), zamiast rosnąć jak (ell(\ell+1)). Nie jest więc operatorem Laplace'a-Beltramiego ani jego prostą wielokrotnością spektralną.

To ważny rezultat: zachowanie kernela FIN i przejście na sferę daje matematycznie spójny operator nielokalny, ale nie odtwarza automatycznie lokalnej geometrii różniczkowej sfery.

## 7. Dyskretyzacja sfery i refinacja icosferyczna

Oddzielnie rozważono lokalny operator Laplace'a-Beltramiego aproksymowany przez cotangensowy operator FEM na siatce icosferycznej.

Wstępne obliczenia eksploracyjne, wykonane z lumped vertex-area mass matrix, dały następującą tabelę:

| Poziom podziału | Wierzchołki | Ściany | Pole wielościanu | Pierwsze dodatnie poziomy |
|---:|---:|---:|---:|---|
| 0 | 12 | 20 | 9.57454138 | 2.000000 (3x), 4.341641 (5x) |
| 1 | 42 | 80 | 11.66593139 | 1.999209 (3x), 5.479913 (5x) |
| 2 | 162 | 320 | 12.32984860 | 1.999908 (3x), 5.864496 (5x) |
| 3 | 642 | 1280 | 12.50649273 | 1.999992 (3x), 5.965858 (5x) |

Pole sfery jednostkowej wynosi:

[
4\pi\approx12.56637061.
]

Trend jest zgodny ze zbieżnością drugiego poziomu w kierunku wartości 6, oczekiwanej dla (ell=2) na jednostkowej sferze.

**Status tej tabeli:** wyniki wstępne, nie są odtwarzane przez dołączony skrypt kwadratury Funk-Heckego. Przed użyciem jako wynik publikacyjny należy dodać osobny skrypt FEM, jawne współrzędne siatki, macierze sztywności i masy oraz testy numeryczne.

## 8. Co wynika, a co nie wynika z badań?

### Wynika

1. Obecny 12-cykl jest strukturą indeksową/grafową i sam nie rozstrzyga o geometrii fizycznej.
2. Sfera daje naturalną bazę harmonicznych (Y_{\ell m}) i krotności (2\ell+1).
3. Ścisły kernel FIN można umieścić w rotacyjnie niezmienniczym operatorze całkowym na (S^2), po określeniu mapowania odległości.
4. Operator nielokalny z tym kernelem nie jest tym samym co lokalny Laplace-Beltrami.
5. Zmiana geometrii i operatora może zmienić strukturę widma oraz kanały stabilności.

### Nie wynika

1. Nie wykazano, że nadsoliton jest sferą ani pełną kulą.
2. Nie wykazano, że cykl jest przekrojem sfery.
3. Nie wykazano, że proponowana mapa odległości jest wymuszona przez FIN.
4. Nie wykazano zachowania dotychczasowych twierdzeń o fazie, stabilności lub dynamice po rozszerzeniu.
5. Nie wyprowadzono radialnego operatora ani sprzężenia radialno-kątowego.
6. Nie ma podstaw do zastąpienia ścisłego rdzenia FIN tym modelem.

## 9. Hipoteza pełnej kuli B³

Kolejnym krokiem jest rozszerzenie z powierzchni (S^2) do pełnej kuli (B^3).

Naturalny rozkład współrzędnych to:

[
(r,\theta,\varphi).
]

Dla lokalnego operatora Laplace'a w trzech wymiarach:

[
\Delta=
\frac{1}{r^2}\frac{\partial}{\partial r}
\left(r^2\frac{\partial}{\partial r}\right)
+
\frac{1}{r^2}\Delta_{S^2}.
]

Rozdzielenie zmiennych prowadzi do radialnych funkcji sprzężonych z harmonicznymi sferycznymi. Dla operatora FIN nie wolno jednak automatycznie przyjąć tego lokalnego Laplace'a jako właściwego operatora. Trzeba wyprowadzić radialną część z reguł teorii albo jawnie oznaczyć ją jako nowy model.

Roboczy podział:

[
A=A_r+A_{\Omega}+A_{\mathrm{int}},
]

gdzie:

- (A_r) opisuje część radialną;
- (A_{\Omega}) opisuje część kątową;
- (A_{\mathrm{int}}) opisuje sprzężenia radialno-kątowe.

To jest schemat organizacyjny, a nie wyprowadzony operator FIN.

### Pytania falsyfikowalne

1. Czy istnieje radialny profil stacjonarny zgodny z ograniczeniami ścisłego kernela?
2. Czy widmo radialno-kątowe ma dodatnią lukę stabilności?
3. Czy pojawiają się nowe mody niestabilne, nieobecne na (S^2)?
4. Czy ograniczenie modelu (B^3) do odpowiedniego sektora daje z powrotem znany model cykliczny?
5. Czy granica refinacji zachowuje dotychczasowe wyniki FIN?
6. Czy mapa odległości i miara objętości wynikają z rdzenia, czy są dodatkowymi założeniami?

## 10. Plan dalszych badań

### Etap I: odtwarzalność
- Dodać niezależny skrypt FEM dla siatek icosferycznych.
- Jawnie zapisać macierze operatora, masy i normalizację.
- Dodać testy symetrii, krotności i zbieżności.
- Odtworzyć widmo 12-cyklu i porównać je z wariantami niecyklicznymi.

### Etap II: most między geometriami
- Wyprowadzić, a nie arbitralnie założyć, odwzorowanie odległości cyklicznej na kąt.
- Zbadać alternatywne mapy i ich wpływ na widmo.
- Określić, czy istnieje granica operatorów lub relacja przeplatania (intertwining) między modelem dyskretnym i ciągłym.

### Etap III: pełna kula
- Zdefiniować radialną miarę i przestrzeń funkcji.
- Wyprowadzić radialny kernel lub operator z jawnych założeń.
- Zbudować sprzężenia radialno-kątowe.
- Zbadać widmo, mody zerowe i stabilność.

### Etap IV: porównanie z FIN
- Sprawdzić, które wyniki rdzenia pozostają niezmiennicze.
- Wykazać, które zależą od cykliczności.
- Nie przenosić wniosków o stabilności bez ponownego dowodu.

## 11. Werdykt wstępny

Badanie wykazało, że istnieje matematycznie spójny sposób rozszerzenia ścisłego kernela FIN na sferę jako rotacyjnie niezmienniczego operatora nielokalnego. Analiza Funk-Heckego daje dokładną strukturę harmonicznych sferycznych, a obliczenia kwadratury są numerycznie stabilne.

Nie wykazano jednak, że sfera jest geometrią wymuszoną przez FIN. Nie wykazano również, że nadsoliton jest pełną kulą. Największą niewiadomą pozostaje most między dyskretnym rdzeniem cyklicznym, ciągłą geometrią sferyczną i ewentualną dynamiką radialną.

Najbardziej wartościowy następny krok to nie dopasowywanie parametrów, lecz wyprowadzenie jednoznacznego operatora radialno-kątowego i sprawdzenie, czy znany rdzeń FIN pojawia się jako jego ograniczenie lub granica.

---

## 12. Artefakty badawcze

Gałąź badawcza:

`research/spherical-kernel-continuum-20261211`

Pliki:

- `spherical_continuum_test_20261211/REPORT_EN.md` - raport testu ciągłego S².
- `spherical_continuum_test_20261211/spherical_kernel_spectrum.py` - odtwarzalny skrypt kwadratury Funk-Heckego.

Kod skryptu używa wyłącznie standardowej biblioteki Pythona. Nie zmienia głównego rdzenia FIN.

## 13. Literatura matematyczna do dalszego wykorzystania

- Funk-Hecke theorem: diagonalizacja operatorów strefowych na sferach przez harmoniczne sferyczne.
- Spherical harmonics and Laplace-Beltrami spectrum: wartości własne (ell(ell+1)/R^2) i krotności (2\ell+1).
- Cotangent FEM Laplacian: dyskretyzacja operatora Laplace'a-Beltramiego na triangulowanych powierzchniach.

Bibliografia szczegółowa i dokładne wydania powinny zostać dodane przy przygotowaniu wersji publikacyjnej.
