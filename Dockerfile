# Build the tool, then ship nothing but the binary.
FROM golang:1.22 AS build
WORKDIR /src
ENV CGO_ENABLED=0 GOOS=linux GOTOOLCHAIN=local GOFLAGS=-trimpath
COPY go.mod ./
COPY cmd ./cmd
COPY internal ./internal
RUN go build -ldflags="-s -w" -o /out/isochron ./cmd/isochron
RUN go vet ./... && go test -count=1 ./...

FROM scratch AS runtime
COPY --from=build /out/isochron /isochron
USER 65532:65532
ENTRYPOINT ["/isochron"]
CMD ["help"]
