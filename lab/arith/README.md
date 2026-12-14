# Potęgowanie modularne na M4 Max

W [64 próbach porównawczych](native.csv) skrócenie czasu dla FLINT wyniosło **11,86% dla testów Millera–Rabina** i **21,33% dla potęgowania w algorytmie Tonellego–Shanksa**. Mierzono pojedynczy wątek, liczby 1001, 1301, 1501 i 2001 cyfr. Wnioski dotyczą tych działań i tych wejść. Wynik pełnego ECPP wymaga osobnego pomiaru.

| Suma median, ms | GMP 6.3 z Homebrew | FLINT, funkcja z 3.7-dev | GMP 6.3, kompilacja lokalna |
|---|---:|---:|---:|
| Silny test PRP, podstawa 2 | 124,328 | 109,589 | 123,510 |
| Potęgowanie dla dodatnich i ujemnych podstaw | 134,764 | 106,024 | 135,131 |

## Metoda

* Porównujemy `mpz_powm` z [funkcją Maëla Hostettlera z FLINT 3.7-dev](https://github.com/flintlib/flint/blob/47cfcea9a83321df209941d24016b7aef43c7440/src/mpn_extras/powmod.c) na istniejącej bibliotece FLINT 3.6.0. Skrypt pobiera tylko ten plik, sprawdza jego SHA-256 i buduje lokalne archiwum. Pozostałe działania FLINT, w tym mnożenie modularne, pochodzą z wersji 3.6.0. Nie instalujemy pełnej nowej wersji. Plik FLINT zachowuje licencję LGPL-3.0-or-later.
* Każdy pomiar obejmuje przygotowanie wykładnika. Dla FLINT doliczamy normalizację, obliczenie odwrotności, przywrócenie znaku i konwersję wyniku. Liczymy wszystkie końcowe kwadraty testu PRP. Dla Tonellego liczymy początkową potęgę. Dalsza część szukania pierwiastka pozostaje poza tym pomiarem.
* Liczby pierwsze to `p1001`, `p1301`, `p1501`, `p2001` z [bench.py](../bench.py). Dla każdego wykładnika dziesiętnego k mamy też sztuczną liczbę złożoną (10^(k/2)+3)·(10^(k/2)+11). Podstawy dla Tonellego to dodatni i ujemny dyskryminant pierwszy o symbolu Kroneckera 1, dobrane oddzielnie dla każdej liczby pierwszej.
* Jedna rozgrzewka i cztery pomiary z odwracaniem kolejności. Sumujemy mediany dla ośmiu wejść w każdej kategorii. [Program](compare.c) porównuje dokładne reszty i wynik decyzji PRP w każdym powtórzeniu. Tryb `--check` obejmuje wszystkie przesunięcia normalizacji 0–63, przypadki użycia tego samego obiektu na wejściu i wyjściu oraz powrót do zwykłego algorytmu.
* Trzecia kolumna pomiarowa zmienia tylko `mpz_powm` przez `dlopen` i `dlsym`. GMP 6.3.0 zbudowano lokalnie za pomocą Apple Clang z `-O3 -mcpu=native` i `--build=applem4-apple-darwin`. Ta wersja używa ścieżki `arm64/applem1` dla całej rodziny Apple M. FLINT nadal korzysta z GMP z Homebrew. Krótkie próby `tune/tuneup -f 0 -p 2` oraz `-p 30` zostały przerwane przez GMP z powodu rozrzutu czasów większego niż tolerancja 1%. Nie użyto niepełnych parametrów. Przy zmianach czasu poniżej 1% brakuje podstaw, aby zalecić lokalny build GMP.

## Odtworzenie

Z katalogu głównego repozytorium na macOS arm64 z zależnościami opisanymi w [instrukcji](../README.md) uruchom

```sh
lab/arith/build.sh
lab/arith/native-gmp.sh
.cm-lab/arith/compare .cm-lab/arith/gmp-build/.libs/libgmp.10.dylib > .cm-lab/arith/replay.csv
python3 -B lab/arith/report.py .cm-lab/arith/replay.csv
```

Wystarczy pierwszy skrypt i `.cm-lab/arith/compare` bez argumentu, aby porównać dwie pierwsze implementacje. Polecenie `python3 -B lab/arith/report.py` odtwarza tabelę z zachowanego CSV bez nowych obliczeń.

## Użycie w CM

W kompilacji z FLINT 3, `-DCM_HAVE_PREINV` i podłączonym `libcm_powmod.a` nowa funkcja jest domyślnie wyłączona. Włącza ją wyłącznie `CM_ECPP_PREINV=1`. Przy włączonym szczegółowym logowaniu potwierdza to wpis `CM_ECPP_PREINV=1 (small-base modular powering)`.

[Funkcja pomocnicza](../../lib/omc-preinv.h) obsługuje dodatni nieparzysty moduł dłuższy niż 22 słowa, dodatni wykładnik oraz niezerową podstawę mieszczącą się co do wartości bezwzględnej w jednym słowie. Jeśli wynik miałby nadpisać moduł, warunki nie są spełnione lub wynik FLINT nie jest poprawnie znormalizowany, CM używa poprzedniej funkcji. Warunki akceptacji dowodu i weryfikatory pozostają bez zmian.
