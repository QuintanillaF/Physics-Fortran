MODULE modulo_leer
        implicit none
contains
!-----------------------------------------------!
!       DATOS SIN ENCABEZADO(MATRIZ REAL)       !
!-----------------------------------------------!
        SUBROUTINE leer_datos_sin_encabezado(archivo_entrada,datos,nfilas,ncols)
                !Declaro variables 
                character(len=*), intent(in) :: archivo_entrada       
                real*8, allocatable , intent(out) :: datos(:,:)
                integer, intent(out) :: nfilas,ncols

                integer::i,j,ios
                character(len=200) ::linea

                !Abro archivo
                open(unit=10,file=archivo_entrada, status="old",action="read")

                !Inicio contadores
                nfilas=0
                ncols=0

                !Leo el archivo linea por linea, la primer linea determina la cantidad de columna y cuento las filas
                do
                        read(10,'(A)',iostat=ios) linea
                        if (ios/=0) exit
                        if(nfilas==0) then
                                ncols=count_words(linea)
                        end if
                        nfilas=nfilas+1
                       end do

                       !Reinicio la lectura del archivo
                       rewind(unit=10)

               !uso un espacio para leer los datos
               allocate(datos(nfilas,ncols))
               !Leo cada fila numerica
               do i=1,nfilas
                 read(10,*)(datos(i,j),j=1,ncols)
               end do
               !Cierro
               close(10)
       end SUBROUTINE leer_datos_sin_encabezado

!-----------------------------------------------!
!       DATOS SIN ENCABEZADO(FILAS)             !
!-----------------------------------------------!

SUBROUTINE leer_filas_reales(nombre, datos, n)
    implicit none
    character(len=*), intent(in) :: nombre
    real(8), allocatable, intent(out) :: datos(:)
    integer, intent(out) :: n
    integer :: unidad, ios, i
    character(len=200) :: linea
    real(8), allocatable :: temp(:)

    unidad = 10
    n = 0

    ! Primero contamos cuántas líneas hay
    open(unit=unidad, file=nombre, status='old', action='read', iostat=ios)
    if (ios /= 0) then
       print *, "Error al abrir el archivo ", nombre
       stop
    end if

    do
       read(unidad, '(A)', iostat=ios) linea
       if (ios /= 0) exit
       if (trim(linea) /= "") n = n + 1
    end do
    close(unidad)

    allocate(temp(n))

    ! Ahora leemos los valores
    open(unit=unidad, file=nombre, status='old', action='read')
    do i = 1, n
       read(unidad, *, iostat=ios) temp(i)
       if (ios /= 0) then
          print *, "Error al leer valor en línea ", i
          stop
       end if
    end do
    close(unidad)

    datos = temp
end SUBROUTINE leer_filas_reales

!-------------------------------------------------------------------!
!                DATOS CON ENCABEZADO(me queda una matriz)          !
!-------------------------------------------------------------------!

SUBROUTINE leer_datos_con_encabezado(archivo_entrada,datos,nfilas,ncols)
        !Declaro variables
        character(len=*),intent(in) :: archivo_entrada
        real*8,allocatable,intent(out) :: datos(:,:)
        integer,intent(out) ::nfilas,ncols

        integer:: i,j,ios
        character(len=200)::linea
        !Abro
        open(unit=20,file=archivo_entrada,status="old",action="read")
        
        !Salto el encabezado
        read(20,'(A)',iostat=ios)linea
        if(ios/=0)then
               stop "Error al leer el encabezado"
       end if

        !Inicio de contadores pero sin encabezado
        nfilas=0
        ncols=count_words(linea)

        !Cuento
        do
            read(20,'(A)',iostat=ios)linea
            if(ios/=0)exit
            if(trim(linea)/="")nfilas = nfilas+1
            end do
            
        rewind(20)
        read(20,*) !salto otra vez el encabezado

        !leo datos
        allocate(datos(nfilas,ncols))
        do i=1,nfilas
                read(20,*,iostat=ios)(datos(i,j),j=1,ncols)
                if (ios/=0) exit
        end do
        !Cierro
        close(20)
end SUBROUTINE leer_datos_con_encabezado

!-------------------------------------------------------!
!               Encabezado pero me quedan filas         !
!-------------------------------------------------------!
SUBROUTINE otra_encabezado(nombre_archivo,lista1,lista2)
        implicit none
        !Nombre y listas
        character(20),intent(in)::nombre_archivo
        real(8),allocatable,intent(out)::lista1(:),lista2(:)
        character(len=100)::linea

        !Variable internas del sistema
        integer::n,i,ios

        open(10,file=nombre_archivo,status="old",action="read",iostat=ios)
        if(ios/=0)then
                print*, "Error al abrir el archivo",trim(nombre_archivo)
                stop
        end if

        read(10,'(A)')linea !Salto

        n=0
        
        do
           read(10,'(A)',iostat=ios)linea
           if(ios/=0)exit
           if(trim(linea) /="")n=n+1
        end do
        
        if (n == 0) then
               print*, "Error: no se encontraron datos en el archivo después del encabezado."
               stop
        end if
        allocate(lista1(n),lista2(n))
        rewind(10)
        read(10, '(A)')linea ! saltar encabezado nuevamente
        do i = 1, n
           read(10,*, iostat=ios) lista1(i),lista2(i)
           if (ios /= 0) then
                   print*, "Error leyendo",i
                   stop
           end if
           end do

         close(10)
end SUBROUTINE otra_encabezado

!----------------------------------------------------------------------------------------------------!
!               DATOS (1ERA COLUMNA STRINGS, EL RESTO NO, Y PRIMERA FILA ENCABEZADO)Ej:guia1-p8      !
!----------------------------------------------------------------------------------------------------!
SUBROUTINE leer_datos_generico(archivo_entrada,dias,datos,nfilas,ncol)
        !Declaro variables
        character(*), intent(in) :: archivo_entrada
        character(len=20), allocatable, intent(out) :: dias(:) !Guardo nombres de tipo string de la 1Col
        real*8, allocatable, intent(out) :: datos(:,:)
        integer, intent(out) :: nfilas, ncol
        character(len=200) :: linea
        integer :: ios, i, j
        real :: valor 

        !Abro
        open(unit=30,file=archivo_entrada,status="old",action="read")

        ! Leer primera línea (encabezado) y descartarla
        read(30,'(A)',iostat=ios) linea

       ! Contar número de columnas (restando una por la primera palabra)
        ncol = count_words(linea) - 1

       ! Contar número de filas
        nfilas = 0
        do
                read(30,'(A)',iostat=ios) linea
                        if (ios /= 0) exit
                                if (trim(linea) /= '') nfilas = nfilas + 1
        end do

       ! Volver al principio (y saltar encabezado de nuevo)
        rewind(30)
        read(30,*)

        ! Reservar memoria
        allocate(dias(nfilas))
        allocate(datos(nfilas, ncol))

! Leer datos
        do i = 1, nfilas
        read(30,*) dias(i), (datos(i,j), j=1,ncol)
        end do

        !Cierro
        close(30)


END SUBROUTINE leer_datos_generico

!-----------------------------------------------------------------------!
!                       Lectura de datos fila(parcial)
!-----------------------------------------------------------------------!
SUBROUTINE leer_filas(nombre_archivo,tmed,tmax,tmin,hum,prec)
        character(len=*),intent(in)::nombre_archivo
        real*8,dimension(12),intent(out) :: tmed,tmax,tmin,hum,prec
        integer :: i
        open(unit=10,file=nombre_archivo,status="old",action="read")
        do i=1,12
                read(10,*)tmed(i)
                end do
        do i=1,12
                read(10,*)tmax(i)
                end do
        do i=1,12
                read(10,*)tmin(i)
        end do
        do i=1,12
                read(10,*)hum(i)
        end do
        do i=1,12
                read(10,*)prec(i)
        end do
        close(10)
end subroutine leer_filas

               

!-------------------------------------------------------------------------------------------------------------!
!FUNCION!
!Contar palabras en una linea
integer function count_words(linea)
        character(len=*), intent(in) ::linea
        integer ::i,en_palabra
        count_words=0
        en_palabra=0

        !Cuento los cambios de "espacio" a sin espaciar para detectar palabras
        do i=1,len_trim(linea)
                if(linea(i:i) /= "") then
                        if(en_palabra==0) then
                                count_words=count_words+1
                                en_palabra=1
                        end if
                else
                        en_palabra=0
                end if
       end do
end function count_words


end MODULE modulo_leer

