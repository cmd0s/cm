# CM 0.4.4-omc2 na M4 Max

14 grudnia 2026 · Lokalny fork CM Andreasa Engego · macOS 27.2.1, arm64

**Do krótkich prób na tym Macu polecam profil `invDefer`.** W porównaniu czterech liczb od 969 do 1301 cyfr wygrał wszystkie osiem par z `fixed24`. Suma median zmalała z 35,55 do 28,30 s, o 20,4%. Oba profile korzystały z tej samej kompilacji, w tym z szybszego sita. Wyniki dotyczą przebiegów od startu programu do zakończenia dwóch kontroli.

## Pełne dowody

Użyłem 12 procesów MPI na localhost, w tym 11 pracowników. Końcowe kontrole CM i GP miały po 11 wątków. Każda komórka z czasem podaje medianę z dwóch prób, w drugiej serii zamieniłem kolejność profili. Czas to `wall_s + gp_s`. Późniejsze sprawdzanie pól Primo, łańcucha oraz sum plików w Pythonie jest poza tym czasem. CM i osobny proces GP korzystają z PARI. Program Primo nie brał udziału w kontroli.

| Liczba | Cyfry | fixed24 | invDefer | Czas krótszy o | Ogniwa | Testy PRP |
|---|---:|---:|---:|---:|---:|---:|
| 10^1000 + 453 | 1001 | 7,869 s | 5,142 s | 34,7% | 70 → 77 | 3206 → 3390 |
| 10^1000 + 10^700 + 2247 | 1001 | 6,382 s | 5,948 s | 6,8% | 69 → 85 | 2594 → 4343 |
| 2^3217 − 1 | 969 | 6,387 s | 4,543 s | 28,9% | 68 → 82 | 3126 → 3866 |
| 10^1300 + 11523 | 1301 | 14,915 s | 12,666 s | 15,1% | 88 → 111 | 5139 → 7756 |

[Pomiary 969–1001 cyfr](omc2-abba.csv) · [Pomiary 1301 cyfr](omc2-1301.csv). Dwie pierwsze liczby posłużyły do wyboru profilu. Dwa ostatnie wejścia sprawdziłem po tym wyborze. W każdej parze powtórzeń tego samego profilu i wejścia otrzymałem ten sam skrót matematycznych pól pierwszej fazy. Konkretne punkty i bajty końcowych certyfikatów mogą się różnić.

### Wpływ samego potęgowania

W dwóch seriach porównałem `fixed24` i `inv24` na czterech takich samych prefiksach zapisanego dowodu 10^2000 + 4561. Użyłem indeksów 0, 5, 10 i 15, czyli p liczących 2001, 1954, 1887 i 1824 cyfry. Każda para miała identyczne p, D, q i liczbę testów PRP. Razem na cztery kroki przypadło 275 testów i 211 bitów postępu. Po odwróceniu kolejności rezultat się powtórzył.

| Suma median na te cztery kroki | fixed24 | inv24 | Czas krótszy o |
|---|---:|---:|---:|
| Wyszukiwanie bez przygotowania | 1,823 s | 1,622 s | 11,0% |
| W tym PRP | 0,738 s | 0,634 s | 14,1% |
| W tym pierwiastki modularne | 0,428 s | 0,338 s | 21,2% |

[16 próbek z SHA-256](omc2-pow.csv). To pomiar wybranych kroków pierwszej fazy. W pełnym dowodzie 1301-cyfrowym `inv24` zachował te same 88 ogniw i dał 14,632 s wobec 14,915 s, czyli 1,9% różnicy. Przy dwóch powtórzeniach tak małą zmianę oceniam ostrożnie.

### Dlaczego nie przeliczam tych procentów na 10 tysięcy cyfr

W trzech próbach od 969 do 1001 cyfr suma median czasu usuwania małych czynników spadła z 7,83 do 1,46 s. Jednocześnie liczba testów PRP wzrosła z 8926 do 11 599, a ich czas z 2,96 do 3,70 s. Na tych wejściach taka zamiana jest korzystna.

W [zapisanym dowodzie 10^9999 + 33603](long-mpi.csv) usuwanie małych czynników zajęło tylko 160,58 s z 40 134,06 s (0,4%), zaś testy PRP 23 228,29 s (57,9%). Koszt PRP rośnie z rozmiarem argumentu. Dodatkowo początkowe B profilu `invDefer` wyniosłoby tam 2²⁶, a w próbach 1001-cyfrowych wynosiło 2²². Nie przeprowadzałem nowego dowodu 10k. Kluczowy dla większych rozmiarów jest pomiar kosztu tych samych kroków przy stałym B i zmienionym potęgowaniu.

## Co się zmieniło

* [Tablica liczb pierwszych](../lib/nt.c) powstaje sitem Eratostenesa dla liczb nieparzystych. [Test](test_sieve.c) porównał z wcześniejszą pętlą GMP wszystkie 9 999 991 poprawnych argumentów MPI, wszystkie 99 991 szeregowych oraz po trzy przypadki poza zakresem. Jednorazowe przygotowanie tablicy MPI w osobnym procesie trwało 22 ms zamiast 765 ms. Ta oszczędność występuje przy pierwszym użyciu tablicy przez dany proces.
* [Wyznaczanie rzędów krzywych](../lib/ecpp.c) wykorzystuje sześć liczb roboczych i przenosi trafienia przez `mpz_swap`. Rozmiar tablicy wyników rośnie z liczbą znalezionych rzędów. Wcześniej alokowano sześć liczb dla każdego dyskryminantu.
* [Adaptacja B w MPI](../lib/mpi.c) przelicza iloczyny po zmianie przedziału długości. Po wznowieniu zaczyna od długości bieżącego p. Stara pamięć podręczna iloczynów na dysku działa tylko dla szerokości 2²⁹. Granica Dmax i ograniczenia liczb klas pozostają zależne od wejścia całego dowodu.
* [Potęgowanie](arith/README.md) korzysta z jednej funkcji rozwojowego FLINT, kompilowanej z lokalnym FLINT 3.6.0. Przełącznik wymaga jawnej kompilacji i aktywacji. Pomiary 1001–2001 cyfr dały 11,86% krótszy czas testów Millera–Rabina i 21,33% krótszy czas potęgowania w algorytmie Tonellego. Samo lokalne GMP dało 0,17% różnicy. Nie zmieniałem bibliotek systemowych.
* W trybie rozstrzygania remisów szacuję koszt pierwiastków na podstawie czynników pierwszych stopnia h/g. Dla t różnych dzielników pierwszych |D| przyjmuję g = 2^(t−1). Wagi z krotnościami wynoszą 1,3 dla 2, 4,5 dla 3 oraz 3,5·p^1,6 dla większych p. To heurystyka inspirowana [kodem FLINT](https://github.com/flintlib/flint/blob/47cfcea9a83321df209941d24016b7aef43c7440/src/ecpp/disc.c). Profile z tej serii mają zerową dawną karę `CM_ECPP_ROOT_PENALTY`, więc koszt rozstrzyga tylko remisy długości malejących q.
* Wariant z rezerwą przy p o co najmniej 512 bitach odkłada krótkie redukcje. Jeśli pierwsza runda nie daje dostatecznego postępu, dodaje najwyżej jedną partię nowych q* przed powrotem do rezerwy. W połączonej puli scala duplikaty q i pomija już wyczerpaną część. Przywraca zwykłe kryterium MPI, z kontrolą cykli. Klasyczne poszukiwanie może trwać dalej. Próg dotyczy kolejności pracy i nie zmienia warunków certyfikacji.

## Profile pomiarowe

| Profil | Ustawienia |
|---|---|
| `fixed24` | `CM_ECPP_MPI_B_BITS=24`, dotychczasowe porządkowanie |
| `auto26` | `CM_ECPP_MPI_ADAPTIVE=1`, `CM_ECPP_MPI_B_BITS=26` |
| `ties26` | `auto26` oraz `CM_ECPP_DEGREE_TIES=1` |
| `defer12` | `ties26` oraz `CM_ECPP_MPI_DEFER_BITS=12` |
| `inv20`, `inv24` | Stałe B odpowiednio 2²⁰ i 2²⁴, `CM_ECPP_PREINV=1` |
| `inv26`, `invTies`, `invDefer` | Odpowiednio `auto26`, `ties26`, `defer12` z `CM_ECPP_PREINV=1` |

Przy adaptacji wykładnik to `min(limit, max(20, ceil(log2(L²/4))))`, gdzie L jest długością bieżącego p w bitach. B w tej tabeli dotyczy jednego pracownika na grupę. W większej konfiguracji MPI liczbę tę mnoży się przez liczbę pracowników w grupie. Opcje adaptacji i remisów przyjmują 0 lub 1, odroczenie 0–64 bitów. Wszystkie są domyślnie wyłączone. Zmienna `CM_ECPP_PREINV` aktywuje funkcję dla wartości 1.

## Pozostałe próby

* [CM 0.4.4-omc1](omc1-b-small.csv) na pierwszej liczbie 1001-cyfrowej uzyskał 9,57, 12,04 i 17,16 s dla stałego B odpowiednio 2²⁴, 2²⁵ i 2²⁶. Dla 2²⁴ łańcuch był identyczny jak w omc2 przy tym samym profilu. [Pierwsza próba adaptacji](omc2-screen.csv) i [porównanie siedmiu profili](omc2-first.csv) pochodzą z wcześniejszych kompilacji roboczych omc2, sprzed włączenia sita. Każdy CSV zawiera odrębny skrót programu.
* [Pojedyncze kroki](STEP.md) z indeksów 0, 4 i 9 pierwszej liczby 1001-cyfrowej przy 12 procesach dały 3,21 ms/bit dla `fixed24`, 2,40 dla `auto26`, 2,55 dla `inv26` i 2,54 dla `invDefer`. Dzielę sumę czasów wyszukiwania przez sumę uzyskanych bitów. Przygotowanie jest liczone osobno. [12 próbek](omc2-samples.csv) i [75 partii PRP](omc2-batches.csv).
* [Jednoczesna praca faz](OVERLAP.md) skróciła próbę 664-cyfrową z 4,60 do 3,93 s przy stałym podziale 6+2 i identycznym łańcuchu. [Zwykły przebieg na ośmiu procesach](omc2-plain8.csv) z tym samym profilem trwał 1,71 s i miał 57 zamiast 59 ogniw. [Pomiary z podziałem](omc2-overlap.csv) obejmują też próbę 386-cyfrową na wcześniejszej kompilacji. Czasy porównuję bez audytu po GP. Zostawiam nakładanie faz jako osobny eksperyment.
* [Prototyp Metal](metal/README.md) przeszedł 33 163 porównania z GMP do 1024 bitów. Przy partii 32 liczb 1024-bitowych osiągnął 0,028× przepustowości jednego wątku GMP. Pozostaje poza CM. W tej wersji CM wyspecjalizowany test przy podstawie 2 zaczyna się dopiero od 3000 bitów.

## Powtórzenie pomiarów

Po przygotowaniu [zależności](README.md) w katalogu repozytorium wykonaj poniższe polecenia. Każda seria wymaga nowej etykiety. Przy pierwszej kompilacji skrypt pobiera jeden przypięty plik FLINT i sprawdza jego SHA-256.

```sh
CM_BUILD_PREINV=1 lab/build-mac.sh omc2
python3 -B lab/bench.py porownanie-omc2 --cases p1001 q1001 m3217 \
    --profiles fixed24 invDefer --repeat 2 --ranks 12 --verify-threads 11
python3 -B lab/report.py porownanie-omc2 > .cm-lab/logs/porownanie-omc2.csv
python3 -B lab/paired.py .cm-lab/logs/porownanie-omc2.csv --cases p1001 q1001 m3217 \
    --baseline fixed24 --profile invDefer --ranks 12 --repeat 2 --include-gp
python3 -B lab/bench.py porownanie-1301 --cases p1301 --profiles fixed24 inv24 invDefer \
    --repeat 2 --ranks 12 --verify-threads 11
python3 -B lab/report.py porownanie-1301
```

Dla wersji bez dodatkowego kodu FLINT użyj `lab/build-mac.sh omc2` i profili bez prefiksu `inv`. Nie zastępuj programu potrzebnego do wznowienia starszego dowodu. Katalog `.cm-lab/candidate` pozostaje osobny.

Do porównania potęgowania na zapisanym wcześniej dowodzie potrzebny jest lokalny katalog źródłowy wraz z sumami plików stanu w `result.json`. Poniższe dwa polecenia wykorzystują wyłącznie jego kopie robocze i nie uruchamiają pełnego dowodu.

```sh
python3 -B lab/step.py potegi-a --source .cm-lab/runs/s2-2001/p2001-fixed24-1 \
    --indices 0 5 10 15 --profiles fixed24 inv24 --ranks 12
python3 -B lab/step.py potegi-b --source .cm-lab/runs/s2-2001/p2001-fixed24-1 \
    --indices 0 5 10 15 --profiles inv24 fixed24 --ranks 12
```

## Sprawdzone zabezpieczenia

Obie kompilacje przeszły `make check`. W wersji bez dodatkowej funkcji FLINT sprawdziłem także `make dist` i obecność nowych nagłówków w archiwum. Linker zgłaszał różnicę między wersją docelową macOS 26.1 a bibliotekami Homebrew dla 27.0. Testy wykonano na 27.2.1.

Testy lokalne objęły kontrolę punktów i eksportu, odrzucanie niepoprawnych certyfikatów, powrót po przerwaniu każdej fazy, cykle, odtwarzanie łańcucha na granicy zmiany B oraz wymuszony powrót do rezerwy przy progu 64 bitów. Tryb pojedynczego kroku wymaga `-1 -f` i odrzuca `-c`. Nie generuje końcowego dowodu. Polecenia testowe są w [instrukcji głównej](../README.md).
