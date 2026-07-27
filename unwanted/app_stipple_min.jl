module App
using GenieFramework
@genietools
@app begin
    @out app_title = "Biodesk Pro"
end
function ui()
    qlayout([
        qpage_container([
            qpage([
                h1("Hello World")
            ])
        ])
    ], view="hHh lpR fFf")
end
@page("/", ui)
end
